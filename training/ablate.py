"""Controlled SIGHT ablations. Run in the prepared data workspace, one worker per GPU."""

import argparse
import ctypes as ct
import csv
import json
import math
import random
import time
import os
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import torch
from rank_sight import rank

L = ct.CDLL(os.environ.get("SIGHT_WALK_LIB", str(Path(__file__).with_name("walk.so").resolve())))
P = ct.c_void_p
c_int = ct.c_int
L.step.argtypes = [P, P, c_int, c_int, P, P, P, P, P, P, ct.c_float]
L.walks.argtypes = [P, P, P, c_int, P, P, P, c_int, c_int, c_int, c_int]


def ptr(t):
    return t.data_ptr()


def stream():
    return torch.cuda.current_stream().cuda_stream


def cu(x):
    return torch.as_tensor(x, dtype=torch.int32, device="cuda").contiguous()


config = json.loads(Path("data/graph.json").read_text())
counts = config["counts"]
off = np.cumsum([0] + counts)
N = int(off[-1])
# A node2vec "homogeneous" walk uses the union, regardless of edge type.
paths = {
    "full": "10022322001",
    "no_walk_ppi": "1023201",
    "no_mouse_ppi": "100232001",
    "no_human_ppi": "102232201",
    "node2vec": None,
    "unbiased": None,
    "unbiased_ht": None,
}


def csr(mode, change=None):
    path = paths[mode]
    if len(counts) != 4 or min(counts) < 1 or counts[0] < 200:
        raise ValueError("Expected four positive block sizes including at least 200 human genes")
    if N > 2**24 or N * 128 >= 2**31:
        raise ValueError("Graph exceeds the sampler index limit")
    seq = [path[i : i + 2] for i in range(len(path) - 1)] if path else ["union"]
    names = list(dict.fromkeys(seq))
    r = []
    c = []
    total = 0
    for name in names:
        x = (
            change[name]
            if change and name in change
            else sp.load_npz("data/" + name + ".npz").tocsr()
        )
        x.sort_indices()
        start, end, pad = (
            (0, N, 0)
            if name == "union"
            else (off[int(name[0])], off[int(name[0]) + 1], off[int(name[1])])
        )
        expected = (end - start, N if name == "union" else counts[int(name[1])])
        if x.shape != expected or x.nnz + total >= 2**31:
            raise ValueError(f"Invalid or too large adjacency {name}")
        x.check_format(full_check=True)
        a = np.full(N + 2, total, dtype=np.int32)
        a[start : end + 1] = x.indptr + total
        total += len(x.indices)
        a[end + 1 :] = total
        r.append(a)
        c.append((x.indices + pad).astype(np.int32))
    types = cu([names.index(k) for k in seq])
    r = cu(np.stack(r))
    c = cu(np.concatenate(c))
    targets = [int(seq[j % len(seq)][1]) if path else 0 for j in range(120)]
    low = cu([off[j] if path else 0 for j in targets])
    size = torch.tensor(
        [counts[j] if path else N for j in targets], device="cuda", dtype=torch.float32
    )
    return r, c, types, low, size


def sample(graph, mode, starts, seed):
    r, c, types, _, _ = graph
    starts = starts.contiguous()
    pos = torch.empty((len(starts), 121), dtype=torch.int32, device="cuda")
    assert starts.dtype == torch.int32 and starts.is_cuda
    ret = L.walks(
        stream(),
        ptr(pos),
        ptr(starts),
        len(starts),
        ptr(r),
        ptr(c),
        ptr(types),
        len(types),
        N,
        seed,
        int(mode == "node2vec"),
    )
    if ret:
        raise RuntimeError(("walks", ret))
    return pos


def optimize(w, state, walks, t):
    m, v, g, active, loss = state
    n = len(w) - 1
    b = len(walks) // 6
    assert (
        b > 0
        and b * 6 == len(walks)
        and walks.is_contiguous()
        and walks.shape[1] == 121
        and loss.numel() >= len(walks) * 4
    )
    scale = 0.01 * math.sqrt(1 - 0.999**t) / (1 - 0.9**t)
    err = L.step(
        stream(), ptr(walks), b, n, ptr(w), ptr(m), ptr(v), ptr(g), ptr(active), ptr(loss), scale
    )
    if err:
        raise RuntimeError(("step", err))
    return loss[: len(walks) * 4].sum()


def init_state(w, b=640):
    return [torch.zeros_like(w) for i in range(3)] + [
        torch.zeros(len(w), device="cuda", dtype=torch.int32),
        torch.empty(24 * b, device="cuda"),
    ]


def check_step():
    torch.manual_seed(2)
    torch.backends.cuda.matmul.allow_tf32 = False
    n = 4000
    b = 20
    for std in [0.25, 1.0]:
        w = torch.randn(n + 1, 128, device="cuda") * std
        w[n] = 0.0
        s = init_state(w)
        w2 = torch.nn.Embedding.from_pretrained(w.clone(), freeze=False, sparse=True, padding_idx=n)
        opt = torch.optim.SparseAdam(w2.parameters(), lr=0.01)
        for t in range(1, 4):
            x = torch.randint(n - 10, (6 * b, 121), dtype=torch.int32, device="cuda")
            x[: b // 2, 7:] = n
            w2.weight.data.copy_(w)
            opt.zero_grad()
            emb = w2(x.unfold(1, 10, 1).contiguous().long())
            z = (emb[:, :, :1] * emb[:, :, 1:]).sum(-1)
            lt = (
                -torch.log(z[:b].sigmoid() + 1e-15).mean()
                - torch.log(1 - z[b:].sigmoid() + 1e-15).mean()
            )
            lt.backward()
            g2 = w2.weight.grad.to_dense()
            opt.step()
            val = optimize(w, s, x, t)
            dif = (s[2] - g2).norm() / g2.norm()
            delta = (w2.weight - w).norm() / (w.norm() + 1e-8)
            print(
                "PyTorch reference",
                std,
                t,
                "loss",
                lt.item(),
                val.item(),
                "relative gradient diff",
                dif.item(),
                "relative weights diff",
                delta.item(),
            )
            assert abs(lt.item() - val.item()) < 0.0004 and dif < 0.001 and delta < 0.001
    print("CUDA gradient and SparseAdam checks PASS")


def check_walk(graph, mode, change=None):
    path = paths[mode]
    starts = cu(np.arange(counts[1]) + off[1])
    starts = starts[::9]
    pos = sample(graph, mode, starts, 221).cpu().numpy()
    assert (pos[:, 0] == starts.cpu().numpy()).all()
    assert (pos >= 0).all() and (pos <= N).all()
    seq = [path[i : i + 2] for i in range(len(path) - 1)] if path else ["union"]
    for key in set(seq):
        x = change[key] if change and key in change else sp.load_npz("data/" + key + ".npz")
        a = off[int(key[0])] if path else 0
        b = off[int(key[1])] if path else 0
        idx = [j for j in range(120) if seq[j % len(seq)] == key]
        u = pos[:, idx].ravel()
        v = pos[:, np.array(idx) + 1].ravel()
        keep = v < N
        assert np.all(u[keep] < N)
        assert np.all(np.asarray(x[u[keep] - a, v[keep] - b]).ravel() > 0)
        stop = u[(~keep) & (u < N)] - a
        assert np.all(np.diff(x.indptr)[stop] == 0)
    print("verified every sampled transition", mode, len(starts) * 120)


def train(mode, graph, seed, out, epochs):
    starts = counts[1] * 5
    batch = 128 * 5
    torch.manual_seed(seed)
    rng = random.Random(seed)
    w = torch.randn(N + 1, 128, device="cuda")
    w[N] = 0
    state = init_state(w)
    ticks = 0
    started = time.monotonic()
    log = []
    _, _, _, low, size = graph
    for epoch in range(epochs):
        if paths[mode] or mode == "unbiased_ht":
            order = torch.randperm(counts[1], device="cuda", dtype=torch.int32) + int(off[1])
            # Repeat within each 128-phenotype batch as in the archived DataLoader.
            split = (counts[1] // 128) * 128
            s0 = torch.cat(
                [order[:split].reshape(-1, 128).repeat(1, 5).flatten(), order[split:].repeat(5)]
            )
        else:
            # Budget-matched all-node starts, one per node plus 4,135 random extras without replacement.
            cycles, extra = divmod(starts, N)
            z = torch.cat(
                [
                    torch.arange(N, dtype=torch.int32, device="cuda").repeat(cycles),
                    torch.randperm(N, dtype=torch.int32, device="cuda")[:extra],
                ]
            )
            s0 = z[torch.randperm(starts, device="cuda")]
        pos = sample(graph, mode, s0, rng.randrange(2**31))
        neg = torch.empty((starts, 5, 121), device="cuda", dtype=torch.int32)
        neg[:, :, 0] = s0[:, None]
        neg[:, :, 1:] = (torch.rand((starts, 5, 120), device="cuda") * size).int() + low
        errs = []
        for j in range(0, starts, batch):
            x = torch.cat([pos[j : j + batch], neg[j : j + batch].flatten(0, 1)])
            ticks += 1
            errs.append(optimize(w, state, x, ticks))
        valid = (pos[:, 9:] != N).float().mean().item()
        err = torch.stack(errs).mean().item()
        if not math.isfinite(err):
            raise RuntimeError("non-finite loss")
        log.append([epoch + 1, err, valid, round(time.monotonic() - started, 3)])
        if epoch in (0, 1, 4, epochs - 1) or (epoch + 1) % 10 == 0:
            print(mode, seed, "epoch loss valid_windows elapsed_s", *log[-1], flush=True)
    # The original ranking uses raw dot products. Keep all human genes in the universe.
    a = w[: counts[0]].cpu().numpy()
    b = w[off[1] : off[2]].cpu().numpy()
    score = b[list(config["traits"].values())] @ a.T
    assert np.isfinite(score).all()
    np.save(out / "scores.npy", score)
    np.save(out / "embeddings.npy", w[:-1].cpu().numpy())
    (out / "trace.json").write_text(
        json.dumps(
            dict(
                model=mode,
                seed=seed,
                path=paths[mode],
                epochs=epochs,
                gpu=torch.cuda.get_device_name(),
                torch=str(torch.__version__),
                trace=log,
            ),
            indent=1,
        )
    )
    return score


def save_rank(path, ranked):
    names = Path("metadata/gene_names.txt").read_text().splitlines()
    if len(names) != counts[0] or len(set(names)) != len(names):
        raise ValueError("Gene names and matrix disagree")
    tmp = path.with_suffix(".tmp")
    with tmp.open("w") as f:
        wr = csv.writer(f, delimiter="\t", lineterminator="\n")
        wr.writerow(["trait"] + ["g" + str(k + 1) for k in range(200)])
        for t, row in zip(config["traits"], ranked, strict=True):
            wr.writerow([t] + [names[j] for j in row])
    tmp.replace(path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=paths)
    ap.add_argument("--seeds", nargs="+", type=int, default=[1])
    ap.add_argument("--epochs", type=int, default=79)
    ap.add_argument("--dest", default="results")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--check-only", action="store_true")
    a = ap.parse_args()
    if a.epochs < 1 or min(a.seeds) < 0 or len(set(a.seeds)) != len(a.seeds):
        ap.error("Use positive epochs and unique nonnegative seeds")
    print(torch.cuda.get_device_name(), a, flush=True)
    graph = csr(a.mode)
    if a.check or a.check_only:
        check_step()
        check_walk(graph, a.mode)
    if a.check_only:
        return
    mat = sp.load_npz("data/rwr.npz")
    for seed in a.seeds:
        out = Path(a.dest) / a.mode / f"seed{seed:02d}"
        out.mkdir(parents=True, exist_ok=True)
        if any(out.iterdir()):
            raise FileExistsError(f"Please use a fresh destination: {out}")
        scores = train(a.mode, graph, seed, out, a.epochs)
        save_rank(out / "dot.tsv", np.argsort(-scores, kind="stable")[:, :200])
        save_rank(out / "rwr.tsv", rank(scores, mat))
        (out / "done").write_text("ok\n")
        print("done", a.mode, seed, flush=True)


if __name__ == "__main__":
    main()

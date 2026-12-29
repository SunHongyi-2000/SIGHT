"""Exercise all original graph variants on a synthetic, nonbiological graph."""

import csv
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy import sparse
import torch

if __package__:
    from . import train
else:
    import train


def toy(folder):
    n = 205
    genes = folder / "genes.txt"
    genes.write_text("".join(f"gene{i}\n" for i in range(n)))
    sizes = [n, 2, 8, 3]
    cfg = dict(counts=sizes, traits={"example0": 0, "example1": 1})
    (folder / "graph.json").write_text(json.dumps(cfg))
    # A cyclic network, with a missing ortholog for every third gene.
    ppi = sparse.eye(n, format="csr") + sparse.csr_matrix(
        (np.ones(n), (np.arange(n), (np.arange(n) + 1) % n)), shape=(n, n)
    )
    hp = sparse.csr_matrix(np.arange(n)[:, None] % 2 == np.arange(2))
    orth = sparse.csr_matrix(np.arange(n)[:, None] % 8 == np.arange(8))
    orth = sparse.diags((np.arange(n) % 3 != 0).astype(float)) @ orth
    mp = sparse.csr_matrix(np.arange(8)[:, None] % 3 == np.arange(3))
    for key, mat in {
        "00": ppi,
        "01": hp,
        "10": hp.T,
        "02": orth,
        "20": orth.T,
        "22": sparse.eye(8),
        "23": mp,
        "32": mp.T,
        "rwr": ppi,
    }.items():
        sparse.save_npz(folder / f"{key}.npz", mat.tocsr())
    return genes, sizes


def check_sampling(folder, sizes):
    for mode, sched in train.SCHEDULES.items():
        mats = train.load_relations(folder, mode, sizes)
        edges, blocks, cycle = train.model_graph(mats, mode, sizes, 1)
        pos, neg = train.sample_paths(
            edges, blocks, cycle, sched, np.arange(blocks[1]), np.random.default_rng(7)
        )
        offsets = np.cumsum((0,) + blocks)
        assert pos.shape == (blocks[1] * sched.walks, 121)
        assert neg.shape == (len(pos) * sched.negatives, 121)
        assert np.array_equal(neg[:, 0], np.tile(pos[:, 0], sched.negatives))
        for step in range(sched.steps):
            j = step % (len(cycle) - 1)
            src, dst = cycle[j : j + 2]
            a = edges[f"{src}{dst}"]
            start, end = pos[:, step], pos[:, step + 1]
            valid = end != offsets[-1]
            assert (start[valid] < offsets[-1]).all()
            if valid.any():
                assert (
                    np.asarray(a[start[valid] - offsets[src], end[valid] - offsets[dst]]) > 0
                ).all()
            stuck = start[(~valid) & (start < offsets[-1])] - offsets[src]
            assert (np.diff(a.indptr)[stuck] == 0).all()
            assert (neg[:, step + 1] >= offsets[dst]).all()
            assert (neg[:, step + 1] < offsets[dst + 1]).all()
        if mode == "full":
            assert (pos == offsets[-1]).any()
        elif mode == "human2":
            assert blocks == (205, 2, 205, 2)
            assert (pos != offsets[-1]).all()
        elif mode == "single":
            assert blocks[1] == 1
            assert edges["10"][0, 1] == 1


def check_loss():
    torch.manual_seed(1)
    rows = torch.tensor([[1, 0, 2, 4, 4], [0, 3, 1, 2, 0]])
    table = torch.nn.Embedding(5, 4, padding_idx=4)
    assert (table.weight[4] == 0).all()
    for sign in (True, False):
        actual = train.objective(table, rows, 3, sign)
        expected = []
        for row in rows:
            for j in range(3):
                for lag in (1, 2):
                    v = table.weight[row[j]] @ table.weight[row[j + lag]]
                    p = v.sigmoid()
                    expected.append(-torch.log((p if sign else 1 - p) + 1e-15))
        reference = torch.stack(expected).mean()
        assert torch.allclose(actual, reference, atol=1e-6)
        g0 = torch.autograd.grad(actual, table.weight)[0]
        g1 = torch.autograd.grad(reference, table.weight)[0]
        assert torch.allclose(g0[:4], g1[:4], atol=1e-6)


def main():
    torch.set_num_threads(1)
    check_loss()
    with tempfile.TemporaryDirectory() as directory:
        folder = Path(directory)
        genes, sizes = toy(folder)
        check_sampling(folder, sizes)
        for mode in train.SCHEDULES:
            out = folder / mode
            depth = 205 if mode == "human1" else 200
            seeds = 25 if mode == "human1" else 50
            train.main(
                [
                    "--mode",
                    mode,
                    "--epochs",
                    "1",
                    "--data",
                    str(folder),
                    "--top-k",
                    str(depth),
                    "--seeds-for-rwr",
                    str(seeds),
                    "--genes",
                    str(genes),
                    "--out",
                    str(out),
                    "--save-embeddings",
                ]
            )
            scores = np.load(out / "scores.npy")
            assert scores.shape == (2, 205) and np.isfinite(scores).all()
            for filename in ("rwr.tsv", "dot.tsv"):
                with (out / filename).open() as handle:
                    rows = list(csv.reader(handle, delimiter="\t"))
                assert len(rows) == 3 and rows[0][0] == "trait"
                for i, row in enumerate(rows[1:]):
                    assert row[0] == f"example{i}"
                    assert len(row) == depth + 1 and len(set(row[1:])) == depth
            assert len(json.loads((out / "trace.json").read_text())["fits"]) == (
                2 if mode == "single" else 1
            )
    print("PASS: typed walks, padding, loss, gradients, four models and two rankings")


if __name__ == "__main__":
    main()

"""Portable training for the four graph designs in the SIGHT main analysis."""

import argparse
import csv
import json
from dataclasses import dataclass, replace
from pathlib import Path
import sys

import numpy as np
from scipy import sparse
import torch

if __name__ == "__main__" or not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from training.rank_sight import rank


# The four blocks contain human genes, human phenotypes, mouse genes and
# mouse phenotypes. Human-only model 2 uses copies for the last two blocks.
BOTH = (1, 0, 0, 2, 2, 3, 2, 2, 0, 0, 1)
SHORT = (1, 0, 0, 1)


@dataclass(frozen=True)
class Schedule:
    epochs: int = 79
    batch: int = 128
    walks: int = 5
    negatives: int = 5
    width: int = 10
    steps: int = 120
    dim: int = 128
    lr: float = 0.01


SCHEDULES = {
    "full": Schedule(),
    "human1": Schedule(width=3),
    "human2": Schedule(),
    "single": Schedule(epochs=999, batch=1, walks=20, negatives=20),
}


def load_relations(folder, mode, sizes):
    """Select and validate the typed adjacency matrices needed for this model."""
    matrices = {}
    keys = ("00", "01", "10")
    if mode in ("full", "single"):
        keys += ("02", "20", "22", "23", "32")
    for key in keys:
        a = sparse.load_npz(folder / (key + ".npz")).tocsr()
        if a.shape != tuple(sizes[int(i)] for i in key):
            raise ValueError(f"Unexpected dimensions for relation {key}")
        a.sum_duplicates()
        a.eliminate_zeros()
        a.sort_indices()
        matrices[key] = a
    if mode == "human2":
        identity = sparse.eye(sizes[0], format="csr")
        matrices.update(
            {
                "22": matrices["00"],
                "23": matrices["01"],
                "32": matrices["10"],
                "02": identity,
                "20": identity,
            }
        )
    return matrices


def model_graph(matrices, mode, sizes, trait_index=None):
    """Return a model-specific view, preserving the input graph for reuse."""
    blocks = tuple(sizes)
    edges = matrices.copy()
    if mode == "human1":
        return edges, blocks[:2], SHORT
    if mode == "human2":
        blocks = blocks[:2] * 2
    if mode == "single":
        if trait_index is None or not 0 <= trait_index < sizes[1]:
            raise ValueError("Missing or invalid target phenotype")
        edges["10"] = edges["10"][trait_index : trait_index + 1].tocsr()
        edges["01"] = edges["10"].T.tocsr()
        blocks = (sizes[0], 1, sizes[2], sizes[3])
    return edges, blocks, BOTH


def sample_paths(edges, blocks, path, schedule, batch, rng):
    """Sample complete sequences before forming sliding context windows."""
    offsets = np.cumsum((0,) + blocks)
    padding = offsets[-1]
    current = np.tile(batch, schedule.walks)
    positive = np.full((len(current), schedule.steps + 1), padding, dtype=np.int64)
    positive[:, 0] = current + offsets[1]

    # Local indices on the left, global embedding indices in the output.
    # Only live walks can take the next step, even if another type has edges.
    alive = np.arange(len(current))
    for step in range(schedule.steps):
        j = step % (len(path) - 1)
        src, dst = path[j : j + 2]
        a = edges[f"{src}{dst}"]
        start = a.indptr[current]
        degree = a.indptr[current + 1] - start
        valid = degree > 0
        alive = alive[valid]
        if not alive.size:
            break
        at = start[valid] + rng.integers(0, degree[valid])
        current = a.indices[at]
        positive[alive, step + 1] = current + offsets[dst]

    # Each negative sequence shares its starting phenotype only. Even its
    # window centers after step zero are independently sampled by node type.
    types = np.resize(np.asarray(path[1:]), schedule.steps)
    negative = np.empty((len(positive) * schedule.negatives, schedule.steps + 1), dtype=np.int64)
    negative[:, 0] = np.tile(positive[:, 0], schedule.negatives)
    negative[:, 1:] = rng.integers(offsets[types], offsets[types + 1], size=negative[:, 1:].shape)
    return positive, negative


def objective(embedding, walks, width, positive):
    """Mean over all windows and context offsets, including padded positions."""
    vectors = embedding(walks)
    windows = walks.size(1) + 1 - width
    left = vectors[:, :windows]
    # Share embedding lookups across overlapping windows to reduce memory.
    terms = []
    for lag in range(1, width):
        right = vectors[:, lag : lag + windows]
        prob = (left * right).sum(dim=-1).sigmoid()
        if not positive:
            prob = 1 - prob
        terms.append(-torch.log(prob + 1e-15).mean())
    return torch.stack(terms).mean()


def fit(graph, schedule, seed, device):
    edges, blocks, path = graph
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    padding = sum(blocks)
    model = torch.nn.Embedding(padding + 1, schedule.dim, padding_idx=padding, sparse=True).to(
        device
    )
    opt = torch.optim.SparseAdam(model.parameters(), lr=schedule.lr)
    trace = []
    for epoch in range(schedule.epochs):
        order = rng.permutation(blocks[1])
        losses = []
        for i in range(0, blocks[1], schedule.batch):
            batch = order[i : i + schedule.batch]
            pos, neg = sample_paths(edges, blocks, path, schedule, batch, rng)
            opt.zero_grad()
            loss = objective(model, torch.as_tensor(pos, device=device), schedule.width, True)
            loss += objective(model, torch.as_tensor(neg, device=device), schedule.width, False)
            loss.backward()
            opt.step()
            losses.append(loss.detach())
        avg = torch.stack(losses).mean().item()
        if not np.isfinite(avg):
            raise ArithmeticError("Non-finite training loss")
        trace.append(avg)
        if epoch == 0 or (epoch + 1) % 10 == 0 or epoch + 1 == schedule.epochs:
            print(f"epoch={epoch + 1} mean_batch_loss={avg:.6f}", flush=True)
    return model.weight[:-1].detach().cpu().numpy(), trace


def write_ranks(out, traits, genes, order):
    with out.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["trait"] + [f"g{j + 1}" for j in range(order.shape[1])])
        for t, row in zip(traits, order):
            writer.writerow([t] + [genes[j] for j in row])


def run(args):
    config = json.loads((args.data / "graph.json").read_text())
    sizes = config["counts"]
    targets = config["traits"]
    if args.trait is not None:
        if args.trait not in targets:
            raise ValueError("Target phenotype absent from graph.json")
        targets = {args.trait: targets[args.trait]}
    genes = args.genes.read_text(encoding="utf-8-sig").splitlines()
    if len(genes) != sizes[0] or len(set(genes)) != sizes[0]:
        raise ValueError("Supply all unique gene names in graph order")
    if not 1 <= args.top_k <= len(genes):
        raise ValueError("Top K must be between 1 and the number of human genes")
    if not 1 <= args.seeds_for_rwr <= len(genes):
        raise ValueError("Invalid number of RWR seeds")
    if not targets or any(i < 0 or i >= sizes[1] for i in targets.values()):
        raise ValueError("Invalid phenotype mapping")
    ppi = sparse.load_npz(args.data / "rwr.npz")
    if ppi.shape != (sizes[0], sizes[0]):
        raise ValueError("Unexpected ranking matrix dimensions")
    schedule = SCHEDULES[args.mode]
    if args.epochs is not None:
        schedule = replace(schedule, epochs=args.epochs)
    if schedule.epochs < 1 or not 0 <= args.seed < 2**63:
        raise ValueError("Use positive epochs and a non-negative 63-bit seed")
    matrices = load_relations(args.data, args.mode, sizes)
    args.out.mkdir(parents=True, exist_ok=False)
    groups = [{t: i} for t, i in targets.items()] if args.mode == "single" else [targets]
    all_scores, fits = [], []
    for j, group in enumerate(groups):
        idx = next(iter(group.values()))
        graph = model_graph(matrices, args.mode, sizes, idx)
        print(f"model={args.mode} fit={j + 1}/{len(groups)}", flush=True)
        emb, losses = fit(graph, schedule, args.seed, args.device)
        query = [0] if args.mode == "single" else list(group.values())
        scores = emb[sizes[0] + np.asarray(query)] @ emb[: sizes[0]].T
        all_scores.append(scores)
        if args.save_embeddings:
            np.save(args.out / f"embeddings_{j:03d}.npy", emb)
        fits.append(dict(traits=list(group), counts=graph[1], path=graph[2], loss=losses))
    scores = np.vstack(all_scores)
    if not np.isfinite(scores).all():
        raise ArithmeticError("Non-finite ranking scores")
    np.save(args.out / "scores.npy", scores)
    direct = np.argsort(-scores, axis=1, kind="stable")[:, : args.top_k]
    write_ranks(args.out / "dot.tsv", targets, genes, direct)
    order = rank(scores, ppi, keep=args.top_k, k=args.seeds_for_rwr)
    write_ranks(args.out / "rwr.tsv", targets, genes, order)
    record = dict(
        mode=args.mode,
        seed=args.seed,
        device=args.device,
        fits=fits,
        top_k=args.top_k,
        seeds_for_rwr=args.seeds_for_rwr,
        torch=str(torch.__version__),
        numpy=np.__version__,
        schedule=vars(schedule),
    )
    (args.out / "trace.json").write_text(json.dumps(record, indent=2) + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=SCHEDULES, required=True)
    parser.add_argument("--data", type=Path, required=True, help="Prepared CSR graph folder")
    parser.add_argument("--genes", type=Path, required=True, help="Ordered human gene symbols")
    parser.add_argument("--out", type=Path, required=True, help="New directory for this run")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--device", default="cpu", choices=["cpu", "cuda"])
    parser.add_argument("--trait", help="Score one target only, restrict training in single mode")
    parser.add_argument("--epochs", type=int, help="Override the archived schedule for testing")
    parser.add_argument("--top-k", type=int, default=200, help="Number of genes to write")
    parser.add_argument("--seeds-for-rwr", type=int, default=50, help="Diffusion seed count")
    parser.add_argument("--save-embeddings", action="store_true")
    run(parser.parse_args(argv))


if __name__ == "__main__":
    main()

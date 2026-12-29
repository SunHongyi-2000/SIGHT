"""CPU implementation of SIGHT human-PPI ranking at k=50, lambda=gamma=0.5.

Usage:
    mat = scipy.sparse.load_npz("data/rwr.npz")  # once, before the seed loop
    indices = rank(scores, mat)                 # shape (n_traits, 200)
    python rank_sight.py --root .              # validate ten archived rankings

Input scores are dot products in the order of metadata/gene_names.txt. Rows
are traits. The caller must not modify mat between calls (normalization cache).
"""

import argparse
from pathlib import Path
import weakref

import numpy as np
from scipy import sparse

_NSEED = 50
_KEEP = 200
_NORMALIZED = (None, None)


def _transition(mat):
    """Preserve float32 column normalization and float64 walks from the source."""
    global _NORMALIZED
    ref, transition = _NORMALIZED
    if ref is not None and ref() is mat:
        return transition
    if not sparse.issparse(mat) or mat.shape[0] != mat.shape[1]:
        raise ValueError("mat must be a square SciPy sparse adjacency matrix")
    raw = mat.tocsr()
    if not np.isfinite(raw.data).all() or (raw.data < 0).any():
        raise ValueError("Invalid human PPI weights")
    # Duplicated edges and self-loop weights must retain their original mass.
    degree = np.bincount(raw.indices, weights=raw.data, minlength=raw.shape[1]).astype(np.float32)
    degree[degree == 0] = 1
    weights = raw.data.astype(np.float32, copy=True)
    weights /= degree[raw.indices]
    transition = sparse.csr_matrix(
        (weights.astype(np.float64), raw.indices, raw.indptr), shape=raw.shape, copy=False
    )
    _NORMALIZED = (weakref.ref(mat), transition)
    return transition


def rank(scores, mat, keep=_KEEP, k=_NSEED):
    """Return the first keep zero-based indices per trait, using k seed genes."""
    scores = np.asarray(scores)
    if (
        scores.ndim != 2
        or scores.shape[1] != mat.shape[0]
        or not 1 <= keep <= scores.shape[1]
        or not 1 <= k <= scores.shape[1]
    ):
        raise ValueError(
            "Validate the score dimensions, number of seeds and number of genes to keep"
        )
    if not np.isfinite(scores).all():
        raise ValueError("Non-finite embedding scores")
    # Resolve exact ties by original gene index for deterministic results.
    seeds = np.argsort(-scores, axis=1, kind="stable")[:, :k]
    return _from_seeds(seeds, _transition(mat), keep)


def _from_seeds(seeds, transition, keep=_KEEP):
    """Batched diffusion with convergence tested separately for each trait."""
    n_traits, k = seeds.shape
    trait = np.ones(n_traits, dtype=np.float64)
    gene = np.zeros((transition.shape[0], n_traits), dtype=np.float64)
    selected = (seeds, np.arange(n_traits)[:, None])
    weight = float(np.float32(1.0 / k))
    done = np.zeros(n_traits, dtype=bool)
    for _ in range(100):
        # Each seed sends half its mass back to its phenotype. The other
        # half flows to gene neighbors. Non-seeds use the unmodified PPI.
        outgoing = gene.copy()
        outgoing[selected] *= 0.5
        new_gene = transition @ outgoing
        new_gene[selected] += (trait * weight)[:, None]
        new_gene *= 0.5
        new_trait = 0.5 + 0.25 * gene[selected].sum(axis=1)
        # The legacy code exits BEFORE assigning the converged iterate.
        done |= np.max(np.abs(new_gene - gene), axis=0) < 1e-8
        if done.all():
            break
        if done.any():
            new_gene[:, done] = gene[:, done]
            new_trait[done] = trait[done]
        gene, trait = new_gene, new_trait
    return np.argsort(-gene.T, axis=1, kind="stable")[:, :keep].astype(np.int64, copy=True)


def _read(path):
    return path.read_text(encoding="utf-8-sig").splitlines()


def validate(root, graph=None):
    """Verify seed extraction and archived 20002_1452 rankings independently."""
    metadata = root / "metadata"
    genes = _read(metadata / "gene_names.txt")
    if len(genes) != 18936 or len(set(genes)) != len(genes):
        raise ValueError("Expected 18,936 distinct genes in matrix order")
    mat = sparse.load_npz(root / "data" / "rwr.npz")
    if mat.shape != (len(genes), len(genes)):
        raise ValueError(f"Unexpected PPI shape {mat.shape}")
    scores = np.zeros((10, len(genes)), dtype=np.float32)
    seeds_match = []
    with np.load(graph or (metadata / "graph.npz"), allow_pickle=False) as src:
        for i in range(10):
            seeds = src[f"seed_0.9999_{i + 1}"][:_NSEED].astype(np.int64)
            if len(set(seeds)) != _NSEED or min(seeds) < 0 or max(seeds) >= len(genes):
                raise ValueError("Invalid archived seed indices")
            stored = _read(metadata / "eczema_embed" / f"{i + 1}.txt")[:_NSEED]
            seeds_match.append([genes[v] for v in seeds] == stored)
            # The graph archive determines the seed list even if files disagree.
            scores[i, seeds] = np.arange(_NSEED, 0, -1)
    indices = rank(scores, mat)
    all_ok = all(seeds_match)
    print(
        "run\tseed_order_identical\tposition_matches\ttop50_overlap\ttop100_overlap\ttop200_overlap"
    )
    for i, row in enumerate(indices):
        expected = _read(metadata / "eczema_expected" / f"{i + 1}.txt")[:_KEEP]
        found = [genes[v] for v in row]
        overlaps = [len(set(found[:k]) & set(expected[:k])) for k in (50, 100, 200)]
        exact = sum(a == b for a, b in zip(found, expected))
        print(i + 1, seeds_match[i], exact, *overlaps, sep="\t")
        all_ok &= exact == _KEEP
    if not all_ok:
        raise SystemExit("One or more archived seed lists or rankings differed")
    print("Verified all ten seed lists and 2,000 ranked positions.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Check archived SIGHT top 200 rankings")
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--graph", type=Path, default=None)
    args = parser.parse_args()
    validate(args.root, args.graph)

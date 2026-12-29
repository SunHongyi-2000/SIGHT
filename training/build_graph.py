"""Build SIGHT graph matrices from normalized TSVs, or try a synthetic graph."""

import argparse
from array import array
import csv
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy import sparse


def rows(path, header):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        if next(reader, None) != header.split():
            raise ValueError(f"{path}: expected tab-separated header {header!r}")
        for number, row in enumerate(reader, 2):
            if len(row) != len(header.split()) or any(not s or s.strip() != s for s in row):
                raise ValueError(f"{path}:{number}: empty or malformed fields")
            if any("\n" in s or "\r" in s or "\t" in s for s in row):
                raise ValueError(f"{path}:{number}: invalid identifier")
            yield number, row


def labels(path):
    names = {}
    for line, (name,) in rows(path, "id"):
        if name in names:
            raise ValueError(f"{path}:{line}: duplicate ID {name!r}")
        names[name] = len(names)
    if not names:
        raise ValueError(f"{path}: empty node set")
    return names


def adjacency(path, header, left, right, threshold=None):
    # Compact integer buffers avoid a Python object for each retained index.
    r, c = array("i"), array("i")
    for number, row in rows(path, header):
        try:
            i, j = left[row[0]], right[row[1]]
        except KeyError as exc:
            raise ValueError(f"{path}:{number}: unknown node {exc}") from exc
        if threshold is not None:
            p = float(row[2])
            if not 0 <= p <= 1:
                raise ValueError(f"{path}:{number}: invalid P value {p}")
            if p > threshold:
                continue
        r.append(i)
        c.append(j)
    x = sparse.coo_matrix(
        (np.ones(len(r), dtype=np.float32), (r, c)), shape=(len(left), len(right))
    ).tocsr()
    x.sum_duplicates()
    x.data.fill(1)
    return x


def interactions(path, genes, directed):
    x = adjacency(path, "source target", genes, genes)
    if not directed:
        x = x.maximum(x.T)
    x = x.maximum(sparse.eye(len(genes), dtype=np.float32, format="csr"))
    x.sort_indices()
    return x.tocsr()


def retain(incidence):
    ids = np.unique(incidence.indices)
    if not ids.size:
        raise ValueError("No gene-phenotype associations retained in one species")
    return incidence[:, ids], ids


def build(source, out, p_threshold=1e-4, rwr=None, directed=False):
    if not 0 <= p_threshold <= 1:
        raise ValueError("Gene P threshold must be within [0, 1]")
    if out.exists():
        raise FileExistsError(f"Choose a new output directory: {out}")
    hg, hp, mg, mp = [
        labels(source / (key + ".tsv"))
        for key in ("human_genes", "human_traits", "mouse_genes", "mouse_traits")
    ]
    h, hi = retain(adjacency(source / "human_edges.tsv", "gene trait p", hg, hp, p_threshold))
    m, mi = retain(adjacency(source / "mouse_edges.tsv", "gene trait", mg, mp))
    orth = adjacency(source / "orthology.tsv", "human mouse", hg, mg)
    if not orth.nnz:
        raise ValueError("At least one orthology edge is required")
    human = interactions(source / "human_ppi.tsv", hg, directed)
    mouse = interactions(source / "mouse_ppi.tsv", mg, directed)
    idx = {old: int(new) for new, old in enumerate(hi)}
    traits = {}
    for n, (alias, name) in rows(source / "targets.tsv", "target trait"):
        if alias in traits or hp.get(name) not in idx:
            raise ValueError(f"targets.tsv:{n}: duplicate target or absent/isolated node {name}")
        traits[alias] = idx[hp[name]]
    if not traits:
        raise ValueError("Supply at least one target")
    ranking = human.T.tocsr() if rwr is None else sparse.load_npz(rwr).tocsr()
    ranking.sum_duplicates()
    if ranking.shape != human.shape or not np.isrealobj(ranking.data):
        raise ValueError("Check dimensions and real weights of the RWR matrix")
    if not np.isfinite(ranking.data).all() or (ranking.data < 0).any():
        raise ValueError("RWR requires finite nonnegative weights")
    if (ranking.diagonal() <= 0).any():
        raise ValueError("RWR requires a positive self-loop for every gene")
    relations = {
        "00": human,
        "01": h,
        "10": h.T,
        "02": orth,
        "20": orth.T,
        "22": mouse,
        "23": m,
        "32": m.T,
    }
    counts = [len(hg), len(hi), len(mg), len(mi)]
    config = dict(
        counts=counts,
        traits=traits,
        p_threshold=p_threshold,
        threshold=1 - p_threshold,
        directed_ppi=directed,
        rwr_source="weighted" if rwr is not None else "embedding_ppi",
        edges={k: int(v.nnz) for k, v in relations.items()},
    )
    out.mkdir(parents=True)
    data, metadata = out / "data", out / "metadata"
    data.mkdir()
    metadata.mkdir()
    for key, matrix in relations.items():
        sparse.save_npz(data / (key + ".npz"), matrix.tocsr(), compressed=False)
    union = sparse.bmat(
        [[relations.get(f"{i}{j}") for j in range(4)] for i in range(4)], format="csr"
    )
    union.sort_indices()
    sparse.save_npz(data / "union.npz", union, compressed=False)
    sparse.save_npz(data / "rwr.npz", ranking, compressed=False)
    np.savez(data / "indices.npz", human=hi, mouse=mi)
    (data / "graph.json").write_text(json.dumps(config, indent=2) + "\n")
    for stem, ids in (
        ("gene_names", hg),
        ("mouse_genes", mg),
        ("human_traits", np.asarray(list(hp))[hi]),
        ("mouse_traits", np.asarray(list(mp))[mi]),
    ):
        (metadata / (stem + ".txt")).write_text("\n".join(ids) + "\n", encoding="utf-8")
    return config


def demo(path):
    """Write a synthetic example containing duplicate associations and isolated phenotype nodes."""

    def write(stem, header, records):
        with (path / (stem + ".tsv")).open("w", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(records)

    for stem, prefix, n in [
        ("human_genes", "G", 205),
        ("human_traits", "T", 121),
        ("mouse_genes", "M", 11),
        ("mouse_traits", "P", 8),
    ]:
        write(stem, "id", ((prefix + str(i),) for i in range(n)))
    write(
        "human_edges",
        "gene trait p",
        [(f"G{i}", f"T{i % 120}", "0.0001") for i in range(205)]
        + [("G0", "T0", "0.00001"), ("G0", "T120", "0.01")],
    )
    write("mouse_edges", "gene trait", ((f"M{i}", f"P{i % 7}") for i in range(11)))
    write("orthology", "human mouse", ((f"G{i}", f"M{i % 11}") for i in range(205)))
    for stem, prefix, n in [("human_ppi", "G", 205), ("mouse_ppi", "M", 11)]:
        write(
            stem, "source target", ((prefix + str(i), prefix + str((i + 1) % n)) for i in range(n))
        )
    write("targets", "target trait", [("example0", "T0"), ("example1", "T1")])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    inp = p.add_mutually_exclusive_group(required=True)
    inp.add_argument("--input", type=Path, help="Normalized TSV folder")
    inp.add_argument("--demo", action="store_true", help="Use synthetic TSVs")
    p.add_argument("--out", required=True, type=Path, help="New project directory")
    p.add_argument("--p-threshold", type=float, default=1e-4)
    p.add_argument("--rwr", type=Path, help="Optional weighted human ranking matrix")
    p.add_argument("--directed-ppi", action="store_true", help="Keep input edge directions")
    args = p.parse_args()
    if args.demo:
        with tempfile.TemporaryDirectory() as tmp:
            demo(Path(tmp))
            manifest = build(Path(tmp), args.out, args.p_threshold, args.rwr, args.directed_ppi)
            demo(args.out / "metadata")
    else:
        manifest = build(args.input, args.out, args.p_threshold, args.rwr, args.directed_ppi)
    print("Graph block sizes", manifest["counts"], "targets", len(manifest["traits"]))

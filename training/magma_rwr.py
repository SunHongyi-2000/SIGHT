"""Rank with MAGMA alone and with the first 50 MAGMA genes as RWR seeds."""

import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from rank_sight import rank


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--project", type=Path, required=True)
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    data = args.project / "data"
    genes = (args.project / "metadata/gene_names.txt").read_text().splitlines()
    traits = list(json.loads((data / "graph.json").read_text())["traits"])
    ranks = {}
    with gzip.open(args.inputs / "rankings.tsv.gz", "rt") as f:
        for row in f:
            t, model, run, *ordered = row.rstrip("\r\n").split("\t")
            if model == "MAGMA":
                if t in ranks or set(ordered) != set(genes) or len(ordered) != len(genes):
                    raise ValueError(f"Unexpected MAGMA ranking for {t}")
                ranks[t] = {g: i for i, g in enumerate(ordered)}
    scores = np.asarray([[ranks[t][g] for g in genes] for t in traits], dtype=float)
    direct = np.argsort(scores, axis=1, kind="stable")[:, :200]
    walk = rank(-scores, sparse.load_npz(data / "rwr.npz"))
    dest = args.out / "no_embedding"
    dest.mkdir(parents=True, exist_ok=False)
    for fname, seq in [("dot.tsv", direct), ("rwr.tsv", walk)]:
        with (dest / fname).open("w", newline="") as f:
            wr = csv.writer(f, delimiter="\t", lineterminator="\n")
            wr.writerow(["trait"] + [f"g{k + 1}" for k in range(seq.shape[1])])
            for t, order in zip(traits, seq, strict=True):
                wr.writerow([t, *(genes[j] for j in order)])


if __name__ == "__main__":
    main()

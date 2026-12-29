"""Convert controlled inputs into aggregate sufficient statistics, without gene IDs."""

import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

from phenolog import read_graph, aggregate, map_genes, METHODS, PAPER


def write_overlaps(folder, out):
    mouse, links, terms = read_graph(folder)
    reverse = defaultdict(list)
    for mp, genes in terms.items():
        for g in genes:
            reverse[g].append(mp)
    out.mkdir(parents=True, exist_ok=True)
    if len(mouse) != 13012 or len(terms) != 10221:
        raise ValueError("Expected manuscript backgrounds")
    with (
        gzip.open(folder / "rankings.jsonl.gz", "rt", encoding="utf-8") as src,
        (out / "mapped.csv").open("w", newline="") as mapped,
        (out / "overlaps.csv").open("w", newline="") as overlaps,
        (out / "example_runs.csv").open("w", newline="") as runs,
    ):
        n, k, r = [csv.writer(f, lineterminator="\n") for f in [mapped, overlaps, runs]]
        n.writerow(["trait", *METHODS])
        k.writerow(["trait", "mp", *METHODS])
        r.writerow(["trait", "mp", "run", "n", "k"])
        eligible = None
        for line in src:
            row = json.loads(line)
            t = row["trait"]
            order = {g: j for j, g in enumerate(row["MAGMA"])}
            keep = map_genes(order, links)
            if eligible is None:
                eligible = keep
            if eligible != keep or len(keep) != 12692:
                raise ValueError("Inconsistent candidate genes")
            mapped_genes = []
            for m in METHODS:
                ls = row["MAGMA"][:100] if m == "MAGMA" else aggregate(row[m], order, 100)
                mapped_genes.append(map_genes(ls, links))
            n.writerow([t, *map(len, mapped_genes)])
            hits = [Counter(mp for g in sub for mp in reverse[g]) for sub in mapped_genes]
            # Include every pair with any overlap, before applying a significance test.
            for mp in sorted(set().union(*hits)):
                k.writerow([t, mp, *(h[mp] for h in hits)])
            for target, mp in PAPER:
                if target == t:
                    for i, run in enumerate(row["SIGHT"], 1):
                        chosen = map_genes(run[:100], links)
                        r.writerow([t, mp, i, len(chosen), len(chosen & terms[mp])])
    with (out / "backgrounds.csv").open("w", newline="") as dst:
        b = csv.writer(dst, lineterminator="\n")
        b.writerow(["mp", "all", "mappable"])
        for mp, genes in sorted(terms.items()):
            b.writerow([mp, len(genes), len(genes & eligible)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    write_overlaps(args.input, args.out)

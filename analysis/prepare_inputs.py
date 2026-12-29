"""Convert per-run SIGHT tables and external symbol lists to analysis inputs."""

import argparse
import csv
import gzip
import json
from pathlib import Path

MODES = {
    "full": "SIGHT",
    "human1": "ppi1",
    "human2": "ppi2",
    "single": "single",
    "th3": "th3",
    "th5": "th5",
    "k25": "k25",
    "k100": "k100",
    "k200": "k200",
}
BASELINES = ("HerGePred", "REGENT", "GWAB", "RWRH", "HumanNet", "ToppGene")
ECZEMA = "20002_1452"


def symbols(path):
    genes = path.read_text(encoding="utf-8-sig").splitlines()
    if not genes or any(not g or "\t" in g or g != g.strip() for g in genes):
        raise ValueError(f"Expected one nonempty symbol per line in {path}")
    return genes


def read_table(path, traits, depth):
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        header, *data = csv.reader(f, delimiter="\t")
    if not header or header[0] != "trait":
        raise ValueError(f"Missing trait header in {path}")
    for trait, *genes in data:
        if trait in rows or len(genes) < depth:
            raise ValueError(f"Duplicate trait or fewer than {depth} entries for {trait} in {path}")
        top = genes[:depth]
        if not all(top) or len(set(top)) != depth:
            raise ValueError(f"Missing or duplicated leading symbol for {trait} in {path}")
        rows[trait] = top
    if set(rows) != traits:
        raise ValueError(f"Trait set differs from MAGMA in {path}")
    return rows


def prepare(runs, baselines, out, references=None, neighbors=None, phenolog_only=False):
    if not phenolog_only and references is None:
        raise ValueError("Provide --references or select --phenolog-only")
    if phenolog_only and neighbors:
        raise ValueError("--neighbors is specific to the benchmark")
    magma = {p.stem: symbols(p) for p in sorted((baselines / "MAGMA").glob("*.txt"))}
    if not magma:
        raise ValueError("Expected MAGMA/<trait>.txt in --baselines")
    traits = set(magma)
    universe = set(next(iter(magma.values())))
    if any(len(g) != len(universe) or set(g) != universe for g in magma.values()):
        raise ValueError("MAGMA must rank the same unique symbols for every trait")
    if not phenolog_only and (len(traits), len(universe)) != (58, 18936):
        raise ValueError("The full benchmark expects 58 traits and 18,936 MAGMA genes")
    records = {
        t: {"trait": t, "MAGMA": g, "SIGHT": [], "H1": [], "H2": []} for t, g in magma.items()
    }
    out.mkdir(parents=True, exist_ok=False)
    versions = {"full": "SIGHT", "human1": "H1", "human2": "H2"}
    stream = None
    try:
        if not phenolog_only:
            stream = gzip.open(out / "rankings.tsv.gz", "wt", encoding="utf-8", compresslevel=3)
        for mode, label in MODES.items():
            if phenolog_only and mode not in versions:
                continue
            depth = (
                100 if phenolog_only else (200 if mode in ("human1", "human2", "single") else 500)
            )
            for i in range(1, 11):
                path = runs / mode / f"seed{i:02d}" / "rwr.tsv"
                for trait, genes in read_table(path, traits, depth).items():
                    if not universe.issuperset(genes):
                        raise ValueError(f"Unknown predicted gene for {trait} in {path}")
                    if mode in versions:
                        records[trait][versions[mode]].append(genes[:100])
                    if stream:
                        print(trait, label, i, *genes, sep="\t", file=stream)
        if stream:
            for trait, genes in magma.items():
                print(trait, "MAGMA", 1, *genes, sep="\t", file=stream)
                for method in BASELINES:
                    path = baselines / method / f"{trait}.txt"
                    ranking = symbols(path)[:500]
                    if len(ranking) < 500:
                        raise ValueError(f"Need 500 ranked positions in {path}")
                    print(trait, method, 1, *ranking, sep="\t", file=stream)
    finally:
        if stream:
            stream.close()
    if not phenolog_only:
        with (out / "references.tsv").open("w", encoding="utf-8") as f:
            for trait in magma:
                for db in ("CTD", "DisGeNET"):
                    for gene in symbols(references / db / f"{trait}.txt"):
                        print(trait, db, gene, sep="\t", file=f)
        if neighbors:
            with (out / "eczema.tsv").open("w", encoding="utf-8") as f:
                for i in range(1, 11):
                    path = runs / "full" / f"seed{i:02d}" / "dot.tsv"
                    print(*read_table(path, traits, 50)[ECZEMA], sep="\t", file=f)
                print(*symbols(neighbors), sep="\t", file=f)
    with gzip.open(out / "rankings.jsonl.gz", "wt", encoding="utf-8") as f:
        for record in records.values():
            print(json.dumps(record, separators=(",", ":")), file=f)
    print(
        f"Prepared {len(traits)} traits, {len(universe)} human genes and ten runs per model in {out}"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, required=True)
    parser.add_argument("--baselines", type=Path, required=True)
    parser.add_argument("--references", type=Path)
    parser.add_argument("--neighbors", type=Path, help="One human STAT3 PPI neighbor per line")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument(
        "--phenolog-only",
        action="store_true",
        help="Read only full, human1, human2 and complete MAGMA rankings",
    )
    prepare(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()

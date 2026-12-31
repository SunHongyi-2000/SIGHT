"""Recompute the manuscript's counts from gene rankings and reference exports.

The manifest in plots/data supplies the design (IDs, methods and cutoffs).
Supplied outcomes are used only in the optional, final --check-paper comparison.
"""

import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
PANELS = dict(
    zip("abcdef", ("single", "ppi1", "ppi2", "node2vec_rwr", "no_walk_ppi_rwr", "no_walk_ppi_dot"))
)
SETTINGS = {
    "p0.001": "th3",
    "p0.00001": "th5",
    "seeds25": "k25",
    "seeds100": "k100",
    "seeds200": "k200",
}
MODELS = (
    "node2vec_rwr",
    "no_walk_ppi_rwr",
    "no_walk_ppi_dot",
    "unbiased_rwr",
    "unbiased_ht_rwr",
    "no_human_ppi_rwr",
    "no_mouse_ppi_rwr",
    "full_dot",
)
COMPARATORS = ("MAGMA", "REGENT", "RWRH", "GWAB", "HumanNet", "HerGePred", "ToppGene")
TRAIT = "20002_1452"


def vote(runs, order, k):
    """Count each run's top-k entries. Resolve equal votes by MAGMA order."""
    if not runs or k < 1 or any(len(r) < k for r in runs):
        raise ValueError(f"Incomplete rankings for K={k}")
    if len(runs) == 1:
        return runs[0][:k]  # preserve repeated entries in concatenated baselines
    votes = Counter(g for r in runs for g in r[:k])
    return sorted(votes, key=lambda g: (-votes[g], order[g]))[:k]


def scores(seq, ref):
    return sum(g in ref for g in seq)


def control_design(rows):
    """Extend the original top-100 manifest to the other cutoffs in Table S4."""
    rows = list(rows)
    if {row["k"] for row in rows} != {"100"}:
        yield from rows
        return
    for row in rows:
        yield row
        for k in ("50", "200"):
            # These two cutoffs have published means but no archived per-trait counts.
            yield dict(row, k=k, hits=None)


def read_inputs(folder, experiments):
    refs = defaultdict(list)
    ranks = defaultdict(dict)
    with (folder / "references.tsv").open(encoding="utf-8-sig") as f:
        for t, db, symbol in csv.reader(f, delimiter="\t"):
            refs[t, db].append(symbol)
    with gzip.open(folder / "rankings.tsv.gz", "rt", encoding="utf-8-sig") as f:
        for line in f:
            trait, model, run, *genes = line.rstrip("\r\n").split("\t")
            group = ranks[trait, model]
            if int(run) in group or not genes or not all(genes):
                raise ValueError((trait, model, run))
            group[int(run)] = genes
    for name in (*MODELS, "MAGMA_RWR"):
        variant, tag = name.rsplit("_", 1)
        for i in range(1, 2 if name == "MAGMA_RWR" else 11):
            base = (
                experiments / variant / f"seed{i:02d}"
                if name != "MAGMA_RWR"
                else experiments / "no_embedding"
            )
            with (base / (tag.lower() + ".tsv")).open(encoding="utf-8-sig") as f:
                rows = csv.reader(f, delimiter="\t")
                if next(rows)[0] != "trait":
                    raise ValueError(f"Malformed header in {base}")
                for t, *genes in rows:
                    if i in ranks[t, name] or len(genes) != len(set(genes)) or len(genes) < 200:
                        raise ValueError((t, name, i))
                    ranks[t, name][i] = genes
    series = {}
    for (t, name), entries in ranks.items():
        expected = 1 if name in (*COMPARATORS, "MAGMA_RWR") else 10
        if set(entries) != set(range(1, expected + 1)):
            raise ValueError(f"Missing or extra runs for {name}, {t}")
        series[t, name] = [entries[i] for i in sorted(entries)]
        if expected > 1 and any(len(x) != len(set(x)) for x in entries.values()):
            raise ValueError(f"Duplicate predicted symbols in {t}, {name}")
    return series, {k: (set(r), len(r)) for k, r in refs.items()}


def replay(inputs, experiments, out, manifest, check):
    series, refs = read_inputs(inputs, experiments)
    out.mkdir(parents=True, exist_ok=True)
    traits = {t for t, db in refs}
    order = {t: {g: i for i, g in enumerate(series[t, "MAGMA"][0])} for t in traits}
    if len(traits) != 58 or any(len(o) != 18936 for o in order.values()):
        raise ValueError("Expected the manuscript's 58 traits and 18,936 MAGMA genes")

    @lru_cache(None)
    def get(t, method, k):
        return vote(series[t, method], order[t], k)

    failures = []
    for name in ("benchmark", "ablations", "controls", "sensitivity", "runs", "eczema"):
        with (
            (manifest / f"{name}.csv").open(encoding="utf-8-sig") as src,
            (out / f"{name}.csv").open("w", newline="", encoding="utf-8") as dest,
        ):
            rows = csv.DictReader(src)
            writer = csv.DictWriter(dest, rows.fieldnames, lineterminator="\n")
            writer.writeheader()
            changes = total = compared = 0
            for r in control_design(rows) if name == "controls" else rows:
                total += 1
                t, db, k = r.get("trait", TRAIT), r["db"], int(r["k"])
                reference, size = refs[t, db]
                if name == "runs":
                    ranked = series[t, "SIGHT"][int(r["run"]) - 1][:k]
                elif name == "ablations":
                    ranked = get(t, PANELS[r["panel"]], k)
                elif name == "sensitivity":
                    ranked = get(t, SETTINGS[r["setting"]], k)
                elif name == "controls":
                    ranked = get(t, r["model"], k)
                else:
                    ranked = get(t, r["method"], k)
                if len(ranked) != k:
                    raise ValueError(f"Incomplete {name} ranking for {t} at {k}")
                hits = scores(ranked, reference)
                if check and r["hits"] is not None:
                    compared += 1
                    if hits != int(r["hits"]) or size != int(r.get("nref", size)):
                        changes += 1
                        if changes <= 2:
                            print("Mismatch", name, r, "calculated", hits, size)
                r["hits"] = hits
                if "nref" in r:
                    r["nref"] = size
                writer.writerow(r)
            print(
                f"{name}: {total} records"
                + (f", {compared} compared, {changes} mismatches" if check else "")
            )
            if changes:
                failures.append((name, changes))

    other = set().union(*(get(TRAIT, m, 100) for m in (*COMPARATORS, "ppi1", "ppi2")))
    unique = set(get(TRAIT, "SIGHT", 100)) - other
    ctd, dgn = [refs[TRAIT, d][0] for d in ("CTD", "DisGeNET")]
    both = unique & ctd & dgn
    neither = unique - ctd - dgn
    info = dict(
        unique=len(unique),
        either=len(unique) - len(neither),
        both=sorted(both),
        neither=sorted(neither),
        STAT3_MAGMA_rank=order[TRAIT]["STAT3"] + 1,
    )
    if (inputs / "eczema.tsv").exists():
        with (inputs / "eczema.tsv").open() as f:
            *seeds, neighbours = list(csv.reader(f, delimiter="\t"))
        if len(seeds) != 10 or any(len(r) != 50 for r in seeds):
            raise ValueError("Expected 10 seed lists with 50 genes each")
        info.update(
            STAT3_seed_runs=sum("STAT3" in s for s in seeds),
            STAT3_links=len(both.intersection(neighbours)),
        )
    if check and (
        len(unique),
        info["either"],
        len(both),
        len(neither),
        info["STAT3_MAGMA_rank"],
        info.get("STAT3_seed_runs"),
        info.get("STAT3_links"),
    ) != (33, 26, 10, 7, 1202, 4, 10):
        failures.append(("eczema case study", info))
    (out / "case.json").write_text(json.dumps(info, indent=2) + "\n")
    print("Eczema", info)
    if failures:
        raise SystemExit(f"Count differences: {failures}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--experiments", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--manifest", type=Path, default=HERE / "plots/data")
    p.add_argument("--check-paper", action="store_true")
    a = p.parse_args()
    replay(a.inputs, a.experiments, a.out, a.manifest, a.check_paper)

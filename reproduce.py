"""Regenerate SIGHT tables and figures from the included aggregate counts."""

import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys

from analysis.phenolog import METHODS, PAPER, upper_tail

BASE = Path(__file__).resolve().parent


def rows(folder, name):
    with (folder / f"{name}.csv").open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


def adjusted(N, M, n, k, ntests):
    if not 0 <= k <= min(M, n):
        raise ValueError("Invalid overlap")
    return min(1.0, upper_tail(N, M, n, k) * ntests)


def enrichment(source, out):
    """Reconstruct every enrichment test from group counts, including nulls."""
    out.mkdir(exist_ok=True, parents=True)
    size = {r["mp"]: (int(r["all"]), int(r["mappable"])) for r in rows(source, "backgrounds")}
    mapped = {r["trait"]: {m: int(r[m]) for m in METHODS} for r in rows(source, "mapped")}
    if (len(size), len(mapped)) != (10221, 58):
        raise ValueError("Incomplete list of traits or terms")
    tests = len(size)
    seen, examples = set(), {}
    totals = dict.fromkeys(METHODS, 0)
    specific = 0
    with (out / "significant_pairs.csv").open("w", newline="") as f:
        write = csv.writer(f, lineterminator="\n")
        write.writerow(["trait", "mp", *[m + "_adjusted_P" for m in METHODS], "SIGHT_only"])
        # Missing rows have k=0 in all methods, hence P=1. All terms count for Bonferroni.
        for r in rows(source, "overlaps"):
            t, mp = r["trait"], r["mp"]
            key = (t, mp)
            if key in seen:
                raise ValueError(f"Duplicate pair {key}")
            seen.add(key)
            M, reduced = size[mp]
            p = {m: adjusted(13012, M, mapped[t][m], int(r[m]), tests) for m in METHODS}
            hits = {m for m in METHODS if p[m] < 0.05}
            for m in hits:
                totals[m] += 1
            exclusive = hits == {"SIGHT"}
            specific += int(exclusive)
            if hits:
                write.writerow([t, mp, *p.values(), int(exclusive)])
            if key in PAPER:
                alt = {m: adjusted(12692, reduced, mapped[t][m], int(r[m]), tests) for m in METHODS}
                if not all(
                    s["SIGHT"] < 0.05 and min(s[m] for m in METHODS[1:]) > 0.05 for s in (p, alt)
                ):
                    raise ValueError(f"Example no longer meets selection thresholds at {key}")
                examples[key] = (int(r["SIGHT"]), mapped[t]["SIGHT"], p["SIGHT"], alt["SIGHT"])
    if (
        len(seen) != 158361
        or totals != dict(SIGHT=2007, MAGMA=23, H1=1180, H2=1529)
        or specific != 754
    ):
        raise ValueError(f"Unexpected result: {len(seen)} nonzero pairs, {totals}, {specific}")
    runhits = {key: {} for key in PAPER}
    for r in rows(source, "example_runs"):
        key = r["trait"], r["mp"]
        run = int(r["run"])
        if run in runhits[key]:
            raise ValueError(f"Duplicate run {run} for {key}")
        runhits[key][run] = adjusted(13012, size[key[1]][0], int(r["n"]), int(r["k"]), tests) < 0.05
    table = out / "table_1_and_s6.csv"
    with table.open("w", newline="") as f:
        write = csv.writer(f, lineterminator="\n")
        write.writerow(
            [
                "trait",
                "mp",
                "overlap",
                "mapped",
                "adjusted_P",
                "restricted_adjusted_P",
                "runs_significant",
            ]
        )
        for key, expected in PAPER.items():
            k, n, p, alt = examples[key]
            passes = sum(runhits[key].values())
            if (
                set(runhits[key]) != set(range(1, 11))
                or (k, n, float(f"{p:.3g}"), float(f"{alt:.3g}"), passes) != expected
            ):
                raise ValueError(f"Failed to reproduce example {key}")
            write.writerow([*key, k, n, p, alt, passes])
    # Keep earlier analysis scripts working with the original file name.
    shutil.copyfile(table, out / "table_1_and_appendix_4.csv")
    summary = dict(
        terms=tests, trait_pairs=tests * len(mapped), significant=totals, SIGHT_only=specific
    )
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("Enrichment checks passed", summary, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("results"))
    p.add_argument(
        "--figures", action="store_true", help="Also render nine PDFs and SVGs using ReportLab"
    )
    p.add_argument("--counts", type=Path, default=BASE / "counts")
    p.add_argument("--plot-data", type=Path, default=BASE / "plots/data")
    a = p.parse_args()
    enrichment(a.counts, a.out / "phenolog")
    cmd = [
        sys.executable,
        "-B",
        str(BASE / "plots/render.py"),
        "--data",
        str(a.plot_data),
        "--out",
        str(a.out / "plots"),
        "--check-paper",
    ]
    subprocess.run(cmd + ([] if a.figures else ["--tables-only"]), check=True)


if __name__ == "__main__":
    main()

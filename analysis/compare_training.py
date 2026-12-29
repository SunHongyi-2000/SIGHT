"""Compare the archived and newly trained CUDA models at the same gene cutoff."""

import argparse
import csv
from pathlib import Path
from statistics import mean

from benchmark import MODELS, read_inputs, scores, vote


def compare(inputs, archived, new, out):
    old, refs = read_inputs(inputs, archived)
    fresh, _ = read_inputs(inputs, new)
    out.mkdir(parents=True, exist_ok=True)
    traits = sorted({t for t, db in refs})
    stats = []
    for model in (*MODELS, "MAGMA_RWR"):
        for cutoff in (50, 100, 200):
            same = 0
            fractions = []
            metrics = {}
            for t in traits:
                order = {g: i for i, g in enumerate(old[t, "MAGMA"][0])}
                x = vote(old[t, model], order, cutoff)
                y = vote(fresh[t, model], order, cutoff)
                frac = len(set(x) & set(y)) / cutoff
                same += int(frac == 1)
                fractions.append(frac)
                for db in ("CTD", "DisGeNET"):
                    ref, size = refs[t, db]
                    metrics[t, db] = (scores(x, ref), scores(y, ref), size)
            for db in ("CTD", "DisGeNET"):
                hits = [metrics[t, db] for t in traits]
                a = mean(100 * x / n for x, y, n in hits)
                b = mean(100 * y / n for x, y, n in hits)
                stats.append(
                    dict(
                        model=model,
                        db=db,
                        k=cutoff,
                        identical_sets=same,
                        mean_set_overlap=mean(fractions),
                        changed_hit_counts=sum(x != y for x, y, n in hits),
                        archive_mean_recall_pct=a,
                        repeat_mean_recall_pct=b,
                        difference_pp=b - a,
                    )
                )
                if cutoff == 100:
                    print(
                        f"{model:18s} {db:9s} {a:.4f} -> {b:.4f} ({b - a:+.4f} pp), "
                        f"{same}/{len(traits)} exact sets"
                    )
    with (out / "training_comparison.csv").open("w", newline="") as f:
        wr = csv.DictWriter(f, stats[0], lineterminator="\n")
        wr.writeheader()
        wr.writerows(stats)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("inputs", "archived", "new", "out"):
        p.add_argument("--" + k, type=Path, required=True)
    args = p.parse_args()
    compare(**vars(args))

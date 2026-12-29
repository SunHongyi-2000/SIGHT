"""Regenerate and cross-check the SIGHT benchmark panels from counts."""

import argparse
from pathlib import Path
import metrics


def main():
    if not __debug__:
        raise SystemExit("Run Python without -O, which would disable the consistency checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    parser.add_argument("--out", type=Path, default=Path("results/plots"))
    parser.add_argument(
        "--tables-only", action="store_true", help="No rendering dependencies needed."
    )
    parser.add_argument(
        "--check-paper",
        action="store_true",
        help="Check numerical anchors of the supplied revision.",
    )
    args = parser.parse_args()
    source, dest = args.data, args.out
    tables = dest / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    refs, hits, recalls, medians, pairs = metrics.benchmark(source, tables)
    comp, points, _ = metrics.ablation_tables(source, tables, refs, hits)
    table = metrics.appendix_table(source, tables, refs, hits, comp)
    curves = metrics.case_study(source, hits, comp)
    sensitivity = metrics.sensitivity(source, refs, hits)
    obs, agg, labels, runs, above = metrics.seed_tables(source, tables, hits)
    if args.check_paper:
        first = sum(
            r["SIGHT"] > max(r[m] for m in metrics.METHODS if m != "SIGHT") for r in medians
        )
        assert first == 11 and all(r["wins"] > r["losses"] for r in pairs)
        assert len(runs) == 60 and all(x > y for x, _, y in runs.values())
        assert [r["above"] for r in above if r["top_k"] == 100] == [37, 47]
        assert [dict(curves[b, "SIGHT"])[100] for b in metrics.DATABASES] == [29, 51]
        # Compare the RWR and direct rankings with the same embeddings.
        for db, expected in zip(metrics.DATABASES, [(40, 12, 6), (50, 5, 3)]):
            pairs_ef = [(comp[b, 100, t, "e"], comp[b, 100, t, "f"]) for b, t in refs if b == db]
            assert metrics.pair_counts(pairs_ef) == expected
        # Rounded mean precision and recall, in paper order for each database.
        expected = [
            (6.14, 11.89, 27.62, 5.83),
            (3.67, 5.13, 19.24, 3.78),
            (4.95, 9.72, 22.19, 4.52),
            (5.19, 9.39, 24.29, 5.14),
            (2.72, 5.11, 10.57, 2.42),
            (6.09, 10.72, 25.31, 5.91),
            (3.19, 6.56, 13.97, 3.73),
            (2.60, 5.12, 10.03, 2.07),
            (3.26, 6.24, 13.16, 2.85),
            (5.69, 10.13, 23.48, 5.63),
            (5.31, 9.86, 23.62, 5.85),
            (4.95, 9.61, 21.31, 5.48),
            (4.62, 9.00, 19.36, 4.28),
            (2.45, 5.99, 10.22, 2.70),
        ]
        assert [
            tuple(float(v) for k, v in row.items() if k != "model") for row in table
        ] == expected
        print("Paper checks passed for the supplied counts.")
    print("Summary tables:", tables)
    if not args.tables_only:
        import design
        import figures

        design.configure(dest)
        figures.recall(recalls)
        figures.ablations(points)
        figures.eczema(curves)
        figures.sensitivity(sensitivity)
        figures.distribution_plot(obs, agg, labels)
        figures.per_run(runs)


if __name__ == "__main__":
    main()

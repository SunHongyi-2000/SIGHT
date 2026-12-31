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
    root = Path(__file__).resolve().parents[1]
    archive = (
        root / "docs/training_comparison.csv" if source.resolve() == root / "plots/data" else None
    )
    s4, s5, legacy = metrics.supplementary_tables(source, tables, refs, hits, comp, archive)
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
        # Supplementary Table S4 in manuscript order. These are checks only.
        expected_recall = {
            "SIGHT": (6.27, 11.89, 17.75, 2.65, 5.83, 10.29),
            "single": (0.19, 5.13, 10.20, 0.19, 3.78, 6.76),
            "ppi1": (5.90, 9.72, 17.10, 1.84, 4.52, 9.98),
            "ppi2": (5.31, 9.39, 15.89, 2.18, 5.14, 9.38),
            "node2vec_rwr": (2.17, 5.11, 9.05, 0.88, 2.42, 4.61),
            "no_walk_ppi_rwr": (5.11, 10.72, 17.77, 2.77, 5.91, 11.15),
            "no_walk_ppi_dot": (5.11, 6.56, 8.99, 2.77, 3.73, 6.46),
            "unbiased_rwr": (1.62, 5.12, 8.27, 0.84, 2.07, 4.39),
            "unbiased_ht_rwr": (3.40, 6.24, 10.92, 1.28, 2.85, 5.15),
            "no_human_ppi_rwr": (4.65, 10.13, 17.57, 2.28, 5.63, 10.61),
            "no_mouse_ppi_rwr": (4.78, 9.86, 14.87, 2.57, 5.85, 9.10),
            "full_dot": (5.40, 9.61, 14.75, 2.48, 5.48, 8.89),
            "MAGMA_RWR": (4.62, 9.00, 14.70, 2.01, 4.28, 7.67),
            "MAGMA": (4.62, 5.99, 7.35, 2.01, 2.70, 3.72),
        }
        assert len(s4) == 84
        for row in s4:
            idx = 3 * metrics.DATABASES.index(row["database"]) + metrics.ABLATION_K.index(
                row["top_k"]
            )
            assert round(float(row["mean_recall_pct"]), 2) == expected_recall[row["model"]][idx], (
                row
            )
        assert [tuple(row.values()) for row in s5] == [
            ("CTD", 50, 27, 18, 13, 0, 58, 0),
            ("CTD", 100, 19, 23, 16, 40, 12, 6),
            ("CTD", 200, 21, 16, 21, 48, 7, 3),
            ("DisGeNET", 50, 40, 8, 10, 0, 58, 0),
            ("DisGeNET", 100, 35, 7, 16, 50, 5, 3),
            ("DisGeNET", 200, 31, 5, 22, 55, 1, 2),
        ]
        assert [
            (float(r["CTD_precision_pct"]), float(r["DisGeNET_precision_pct"])) for r in legacy
        ] == [
            (6.14, 27.62),
            (3.67, 19.24),
            (4.95, 22.19),
            (5.19, 24.29),
            (2.72, 10.57),
            (6.09, 25.31),
            (3.19, 13.97),
            (2.60, 10.03),
            (3.26, 13.16),
            (5.69, 23.48),
            (5.31, 23.62),
            (4.95, 21.31),
            (4.62, 19.36),
            (2.45, 10.22),
        ]
        print(
            "Table S4 sources:",
            sum(r["source"] == "phenotype_hits" for r in s4),
            "of 84 means computed from phenotype counts, remainder from archived means.",
        )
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

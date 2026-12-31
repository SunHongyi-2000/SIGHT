# Replaying the analyses

## Included sufficient statistics

Each row in the six [plot input tables](../plots/data) describes the number of matching entries for a given analysis condition. The manuscript calculations use 58 phenotypes and two reference databases. Only **benchmark.csv** carries the reference sizes. Plot code checks that these are constant within each database and phenotype. The method and column definitions are in the [plot documentation](../plots/README.md).

For Supplementary Table S4, the six extra controls have per-phenotype counts at 100 genes. The default workflow uses [archived means](training_comparison.csv) for these controls at 50 and 200 genes. The separate ranking workflow below computes all cutoffs directly. The paired comparisons in Supplementary Table S5 use only the benchmark and ablation counts.

Four tables in [counts](../counts) are sufficient to recompute the enrichment tests for Table 1 and Supplementary Table S6. Both `table_1_and_s6.csv` and the earlier `table_1_and_appendix_4.csv` contain the same results.

| File | Columns and interpretation |
| --- | --- |
| backgrounds.csv | Mouse term, number M annotated in the 13,012-gene universe and in the restricted 12,692-gene universe |
| mapped.csv | Distinct mouse ortholog count n per human trait and ranking method |
| overlaps.csv | Intersection count k per trait, term and method. Omitted pairs have k = 0 in all four rankings. |
| example_runs.csv | Ortholog count n and overlap k for each of ten SIGHT runs for the eight illustrative pairs |

The sparse representation retains all 158,361 pairs with any overlap, before significance filtering. The remaining 434,457 pairs have P = 1. For each method and human trait, compute the one-sided hypergeometric upper tail and multiply by 10,221, capping at one. There are 592,818 tests per method. A SIGHT-only pair passes for SIGHT and fails to pass for the three other rankings. The eight examples additionally require all comparator adjusted P values to be strictly greater than 0.05. These are within-method tests. They do not test a difference between methods.

## Starting with gene lists

To use the published rankings, follow the [benchmark and phenolog archive instructions](../data/README.md). The commands below describe the separate workflow for rebuilding inputs from your own files.

Prepare the [ranking and reference inputs](inputs.md), [mouse annotations](phenolog.md) and [additional model outputs](../training/README.md) first. Use new output directories. The following commands assume the historical study configuration.

~~~sh
python analysis/benchmark.py --inputs data/analysis --experiments results/experiments \
  --out results/from_ranks --check-paper
python analysis/phenolog.py --input data/analysis --out results/from_orthologs --check-paper
python analysis/export_overlap.py --input data/analysis --out results/from_orthologs/counts
python reproduce.py --plot-data results/from_ranks --counts results/from_orthologs/counts \
  --out results/recomputed
~~~

The first command reads the paper design from the included tables (phenotypes, methods, settings and cutoffs). It computes the hit counts from rankings and database membership. **--check-paper** compares 19,312 hit counts against the archived inputs. The six controls expand to 2,088 rows at 50, 100 and 200 genes. For the additional 1,392 rows, the final command checks the resulting mean recalls against Supplementary Table S4. The output **case.json** contains the eczema candidate sets, MAGMA rank of STAT3 and, when available, its seed and neighbor counts. The second command independently scores the human-mouse pairs with gene identities, including the gene rankings for the obesity example in Supplementary Table S7. The last two commands rebuild the sufficient statistics and repeat the count analysis.

For new rankings, omit **--check-paper** in the first two commands. Run **python plots/render.py --data results/from_ranks --out results/fresh** for fresh plots. The root reproduction command always enforces historical checks. Avoid publishing output files that contain gene-level data without checking data use terms.

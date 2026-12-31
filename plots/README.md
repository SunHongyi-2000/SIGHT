# Rebuild the quantitative figures and Supplementary Tables S4 and S5

This workflow calculates the plotted statistics from six tables of hit counts.
It writes vector graphics for Figures 3–5 and Supplementary Figures S1–S6
(Sections S3 and S4). Figures 1 and 2 are conceptual diagrams. The counts
are sufficient for this step. They cannot identify which genes were selected,
recreate upstream training, or verify the identities of the eczema candidates.

## Run from the repository root

For numeric checks and CSV tables, only the Python standard library is required.

```sh
python plots/render.py --out results/plots --tables-only --check-paper
```

For both tables and figures, install ReportLab in the active environment.

```sh
python -m pip install -r plots/requirements.txt
python plots/render.py --out results/plots --check-paper
```

The command writes eight CSV summaries in `tables/`, nine PDFs in `pic/` and
nine SVG files in `svg/` under the specified output directory. It overwrites
files with those names. Use a fresh output directory for a new analysis.
Use `--data DIRECTORY` to supply six replacement CSV files with the same schemas,
panel definitions, methods and phenotypes. Custom data must include all three
cutoffs for each extra control, as produced by [the ranking workflow](../docs/replay.md).
Omit `--check-paper` when testing revised counts. The figure axis limits are tuned for the paper.

ReportLab uses standard PDF Helvetica by default. To embed the original font,
set `SIGHT_FONT_DIR` to a local directory containing `Arial.ttf`, `Arial Bold.ttf`
and `Arial Italic.ttf`. Fonts are not redistributed. PDF bytes can depend on
the font files and software versions. Data checks are independent of fonts.

## Inputs and calculations

Each row is a count for a phenotype and a specified setting. The tables contain
no participant records, genes, gene ranks, reference lists or GWAS statistics.
All records use CTD or DisGeNET as `db`. The `trait` values identify UK Biobank
phenotypes. The evaluation uses the combined-sex analyses of 58 phenotypes.

| File under `data/` | Rows | Scope |
| --- | ---: | --- |
| `benchmark.csv` | 5,568 | Hits and number of reference genes for eight methods, two databases and six cutoffs |
| `ablations.csv` | 2,088 | Comparator hits for panels a to f, two databases and K of 50, 100 and 200 |
| `controls.csv` | 696 | Six additional controls at K = 100 for Supplementary Table S4 |
| `eczema.csv` | 4,000 | Eczema/dermatitis (20002_1452), ten methods and every integer K from 1 through 200 |
| `sensitivity.csv` | 3,480 | Two alternative MAGMA thresholds and three alternative seed counts |
| `runs.csv` | 3,480 | Per-run hits for ten individual runs, two databases and three cutoffs |

For each phenotype and database, precision is `hits / k` and recall is
`hits / nref`. The denominator `nref` comes from `benchmark.csv`. Each
phenotype receives equal weight in means. Boxplots use linearly interpolated
quartiles and whiskers extending to observations within 1.5 interquartile
ranges of the quartiles. Numbers of wins and losses are evaluated per phenotype.
At fixed K and phenotype, either metric gives the same direction of change.

| Manuscript location | Output stem | Details |
| --- | --- | --- |
| Figure 3 | `recall2` | Same MAGMA rank order for both reference databases. This revision corrects 22 historical DisGeNET MAGMA counts. |
| Figure 4 | `ppi2_all_cutoffs` | Every panel uses the original SIGHT counts in `benchmark.csv`. Panels d to f compare separately trained variants with the original predictions. |
| Figure 5 | `20002_1452` | The HerGePred ranking matches Figure 3. The selected version yielded 33 SIGHT-specific genes in the upstream case analysis. |
| Supplementary Figures S1 and S2 | `hyperth`, `hyperpara` | The shared default has MAGMA P at most 0.0001 and 50 RWR seed genes. Other settings change one choice at a time. |
| Supplementary Figure S3 | `aggregation3` | Aggregate precision compared with the distribution of individual runs at 50 and 100 genes |
| Supplementary Figures S4–S6 | `randomseed_rep_50`, `randomseed_rep_100`, `randomseed_rep_200` | Per-run counts for aggregate higher, equal and lower precision |
| Supplementary Table S4 | `tables/supplementary_table_s4.csv` | Mean recall (%) for 14 models, two databases and three cutoffs |
| Supplementary Table S5 | `tables/supplementary_table_s5.csv` | Lower, equal and higher recall for SIGHT to panel e and panel e to panel f |

For S4, `phenotype_hits` identifies values calculated from 58 hit counts and
their reference sizes. The bundled counts cover 60 of 84 cells. For six
additional controls at 50 and 200 genes, the workflow reads the 24
`archived_mean` values from the `archive_mean_recall_pct` column of
[training_comparison.csv](../docs/training_comparison.csv). Custom data
directories never use that fallback. The ranking workflow supplies 2,088
control counts and recomputes all 84 cells. In S5, lower means recall fell
after the indicated change. Each comparison covers the same 58 phenotypes.

The older `tables/appendix_table_3.csv` output remains available for scripts
that read top-100 precision and recall. Use the S4 file for the current paper.

In the source rankings, SIGHT and both human-only models aggregate ten runs
at each K. Selection frequencies determine the ordering and MAGMA ranks break
ties. Recomputing each K can produce non-nested lists. The plotted eczema
curves can therefore decrease between two adjacent K values.

Panel identifiers a to f refer to single-phenotype, human-only 1, human-only 2,
node2vec with RWR, PPI only in ranking, and direct ranking without PPI steps.
In the legacy export, `published_SIGHT` is the archive key for the original
full-model ranking. `ppi1` and `ppi2` are the two human-only models.
The additional controls are unbiased walks from all nodes or human phenotypes
only, omission of human or mouse PPI transitions, direct ranking with the full
metapath, and RWR from MAGMA seed genes.

## Validation

`--check-paper` verifies the 11 of 12 strict median wins, 24 comparisons with
more wins than losses, all 84 mean recalls in Table S4 at manuscript precision,
all 36 paired counts in Table S5, the eczema Top 100 counts, the 37 and 47
above-median counts at Top 100, and the 60 individual-run comparisons.
The program also checks the 80 overlapping Figure 3 and Figure 5 counts
and the 12 Figure 4 and Figure 5 human-only counts. These checks test the
archived plot data and analysis code. Independent evaluation requires the
corresponding rankings and licensed reference datasets.

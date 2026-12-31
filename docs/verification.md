# Verification record

The reference analysis uses one SIGHT ranking source in every panel of Figure 4. All conclusions below refer to the revision with the 33-gene eczema comparison, a shared MAGMA ranking in both databases, and five supplementary sections (S1–S5). The numerical checks are separated by starting point.

## Aggregate tables

A clean Python standard-library run recomputed the four methods' enrichment tests across all 58 × 10,221 phenotype pairs, including zero-overlap pairs. Significant totals were 2,007 for SIGHT, 23 for MAGMA, 1,180 for human-only model 1 and 1,529 for human-only model 2. Exactly 754 pairs passed for SIGHT alone. Both backgrounds and the ten individual-run checks for each selected example are included. Obesity met the threshold in one individual run and eczema in ten. These are sensitivity checks on the same data.

The workflow checks the paper's recall comparisons and all 60 aggregate versus single-run comparisons. For Supplementary Table S4 it computes 60 mean recalls from counts and reads 24 archived means for the six additional controls at 50 and 200 genes. The `source` field in the output distinguishes them. All 36 paired counts in Supplementary Table S5 are computed from phenotype-level hits. With the original local Arial fonts and ReportLab 4.4.10, the rebuilt nine quantitative PDFs matched the nine revision PDFs byte for byte. Without those fonts, numeric tests are unchanged and PDF bytes may differ.

## Replay with archived inputs

With the authors' research inputs, the ranking-level evaluator recomputed the following records directly from gene lists and separate reference exports. It used the archived HerGePred output consistently and the same MAGMA order for both references.

| Input table | Counts compared | Differences |
| --- | ---: | ---: |
| Benchmark, Figure 3 | 5,568 | 0 |
| Ablations, Figure 4 | 2,088 | 0 |
| Extra controls at 100 genes, Supplementary Table S4 | 696 | 0 |
| Eczema curve, Figure 5 | 4,000 | 0 |
| Threshold and seed sensitivity | 3,480 | 0 |
| Individual runs | 3,480 | 0 |
| Total | 19,312 | 0 |

For the same six controls we computed 1,392 further hit counts at 50 and 200 genes. The public inputs contain means for these additional settings, so the count comparison above excludes those rows. Recomputing Supplementary Table S4 from rankings matched all 84 mean recalls to six decimal places in percent. The paired changes matched all 36 counts in Supplementary Table S5.

The eczema replay recovered 33 SIGHT-specific genes at K = 100. Of these, 26 occurred in either reference, 10 in both and 7 in neither. STAT3 ranked 1,202nd in MAGMA and appeared in four of ten seed sets. Its archived network neighborhood contained the ten genes in both references.

The gene-level enrichment replay used the archived 1,740 individual model rankings, 58 MAGMA rankings, orthology and annotation sets. It reproduced the pair totals above and the 64 adjusted P values for eight examples across four methods and two backgrounds. For obesity, 58 human genes mapped to 60 distinct mouse genes. The four contributors were RTP1, OR8A1, OR51E2 and PTEN. Their SIGHT, human-only and MAGMA ranks matched Supplementary Table S7. The original E66 MAGMA output is needed to verify the gene-level P values. These gene identities and ranks require the [gene-level inputs](phenolog.md).

Graph reconstruction checked 13,483 orthology links and 200,285 mouse phenotype edges against archived tensors. All three human cutoffs matched. The main graph has 864,873 human gene-phenotype links. The archived RWR matrix differs from binary human PPI in five self-loop weights. The RWR implementation reproduced 2,000 of 2,000 eczema ranking positions from the ten archived seed lists.

## Training checks

The portable full, single-phenotype and two human-only designs were exercised on synthetic examples and one-epoch pilots using the study graph. The loss and gradients were compared with the historical training objective on synthetic batches. Historical random states and all upstream processing details are incomplete. The pilots establish that the implementations run, without establishing exact retraining of the original study models.

A separate CUDA rerun completed seven settings × ten seeds × 79 epochs from the reconstructed study graph. The MAGMA controls were regenerated. Substituting these new ablation results while keeping the original main rankings fixed reproduced all reported hit counts in Figure 4d–f and the top-100 means in Supplementary Table S4. The rerun did not replace the main SIGHT reference.

[Training comparison](training_comparison.csv) compares the two CUDA batches at cutoffs 50, 100 and 200. The identical-set counts ignore order. Top 100 reference hit counts were unchanged, although the unbiased human-phenotype-start control differed in one of 58 selected sets. At 200 genes, that control changed one DisGeNET hit count. Mean recall moved from 5.1465% to 5.1440%, a difference of -0.0025 percentage points. Individual rankings can vary across runs and devices.

See [data sources and limitations](data.md) for the steps upstream of the normalized inputs. The replay does not independently recompute historical GWAS, MAGMA or the six other external pipelines from their primary sources.

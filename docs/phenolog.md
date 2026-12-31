# Phenolog enrichment and robustness

This replay starts at the ranked human gene lists, orthology links and mouse
phenotype annotation sets. It uses the Python standard library. Run it from the
repository root. Use the [included study archive](../data/README.md#phenolog-analysis) or supply equivalent files.

```sh
python -m unittest discover -s tests -p 'test_phenolog.py'
unzip data/SIGHT-phenolog-v1.zip
python analysis/phenolog.py --input sight-data/phenolog --out results/from_genes --check-paper
```

The first command runs synthetic tests. Extract the study archive only once.
Use a fresh output directory for each analysis.
For other cohorts omit `--check-paper`. The default cutoff is 100. Set
`--cutoff K` to a positive integer no greater than the shortest run.

## Inputs

All IDs are case-sensitive strings. Use UTF-8, tab separators for TSV files,
no header lines, and matching mouse gene IDs in all three gene files. Matrix
column indices work if the same indexing scheme is used throughout.

| File | Contents |
|---|---|
| `mouse_genes.txt` | One ID per line for every mouse gene in the graph, including genes with no human ortholog. |
| `ortholog.tsv` | Two columns, human gene and mouse gene. Keep each pair for many-to-many mappings. |
| `annotations.tsv` | One row per mouse phenotype. First field is the MP ID and remaining fields are the IDs of all associated mouse genes. Include a row containing the MP ID alone for any empty term in the family of tests. |
| `rankings.jsonl.gz` | Gzip-compressed JSON Lines, one record per human phenotype. Each record holds the phenotype ID, a complete MAGMA ordering and individual runs of all three models. |

An illustrative JSON record for a two-gene universe, two runs and K = 1 is

```json
{"trait":"example","MAGMA":["B","A"],"SIGHT":[["A"],["A"]],"H1":[["B"],["B"]],"H2":[["B"],["B"]]}
```

Use complete human candidate lists in increasing MAGMA P order, with the
original rank order preserved for ties. This defines the eligible human gene
universe and breaks ties in voting. Each model run supplies at least the first
K distinct human genes in descending order of its final score. H1 uses the
short human-only metapath and H2 duplicates the human graph. The original study
uses 58 combined-sex rankings of 18,936 human genes, ten runs per model and
trait, and the main gene-level P threshold of 0.0001. Neither the MAGMA P values
nor a human-only aggregate constructed at another cutoff can substitute for
these per-run orders.

## Computation and outputs

For each model, vote on inclusion among the first K genes within each run.
Order by decreasing vote count and then increasing MAGMA rank. Use the first
K genes from the resulting order, or directly from MAGMA for the comparator.
Map them to a set of distinct mouse orthologs. Count each mouse gene once
even if multiple human genes map to it.

The one-sided hypergeometric tail is the probability of at least k hits when
drawing n distinct mouse genes from N, of which M carry the MP annotation.
The calculation sums integer combination counts before the final division.
Bonferroni adjustment multiplies the tail probability by the full number of MP
terms, including zero-hit terms, and caps it at one. The family is separate
for each human trait and method. Significance requires adjusted P below 0.05.

- `summary.json` reports the number of significant pairs per method. The
  manuscript checks are 2,007 for SIGHT, 23 for MAGMA, 1,180 for H1, 1,529 for
  H2 and 754 significant for SIGHT alone.
- `pairs.tsv` contains all four method results for each pair significant in
  any method, plus manuscript examples when present. The `sight_only` flag
  describes the pair and repeats on its four method rows. Filter to SIGHT
  before counting. The `p` column is raw and `adjusted_p` is corrected.
- `examples.tsv` is written when one or more of the eight selected pairs are
  present. It includes all four adjusted P values under both backgrounds,
  human genes contributing to SIGHT overlap, and the count of individual SIGHT
  runs reaching the corrected threshold. Fields ending in `_rank` refer to
  SIGHT and are empty outside the top K. These fields support the obesity
  example. Comparator columns ending in `_p` are adjusted.
- `supplementary_table_s7.tsv` is created when the input includes obesity
  (E66) and abnormal olfactory bulb development (MP:0002739). It lists each
  contributing human gene in SIGHT rank order. SIGHT, H1 and H2 ranks are
  one-based within each model's aggregate top K, with blanks for absent genes.
  The MAGMA rank uses the complete E66 ordering. At K = 100, `--check-paper`
  verifies all four genes and their ranks against Supplementary Table S7.
  The gene-level MAGMA P values require the original E66 MAGMA output and
  cannot be recovered from rank order. This file omits that column.

The sensitivity analysis restricts the 13,012 mouse genes to the 12,692 linked
to the full human candidate universe. It recalculates M for each of the eight
examples while holding aggregate rankings fixed. The individual-run check uses
the original background and the same 10,221-term correction. The expected
counts in manuscript order are 10, 8, 4, 3, 6, 4, 4 and 1 out of ten. The
eight examples are selected by fixed identifiers. Reported values serve only
as checks after computation.

These are checks of enrichment within each ranking. They do not test a
difference between two methods. The runs use shared data and contribute to
the aggregate ranking. Mouse annotations also informed model fitting, so the
checks assess sensitivity to background and training variation. Validation
requires independent evidence.

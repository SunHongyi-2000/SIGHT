# Data sources and preprocessing boundaries

This revision evaluates 58 UK Biobank phenotypes. The repository contains [study archives](../data/README.md) as well as derived counts in [plots/data](../plots/data) and [counts](../counts). It excludes participant records, raw genotypes, SNP-level GWAS files, model checkpoints and the CTD and DisGeNET reference lists.

## Which inputs do I need?

- **Figures 3–5, Figures S1–S6, Table 1 and Tables S4–S6.** Run `python reproduce.py --figures` after installing [the plotting dependency](../plots/requirements.txt). For S4, 24 of 84 values use the [archived control means](training_comparison.csv). See [replay](replay.md) for the count and ranking workflows.
- **Gene-level evaluation.** Use the [benchmark archive](../data/README.md#benchmark-rankings) with separately obtained reference lists. The [phenolog archive](../data/README.md#phenolog-analysis) includes the gene rankings, orthology links and mouse annotations for the [enrichment analysis](phenolog.md) and the ranks in Table S7. Gene-level MAGMA P values require the E66 MAGMA results.
- **Training.** Extract the [training graph](../data/README.md#training-graph) or use your own [normalized graph inputs](graph.md). The [synthetic example](../README.md#try-training-without-study-data) checks the training workflow without study data.

Follow the access and licensing terms of each provider. The links below identify data sources. Current downloads may differ from the study snapshots.

## Data sources

| Source | Study use and archived conventions |
| --- | --- |
| [Neale Lab UK Biobank, Round 2](https://www.nealelab.is/uk-biobank) | One graph node per available GWAS file, including sex strata and multiple file versions. Evaluation uses files labelled both_sexes. |
| [MAGMA](https://cncr.nl/research/magma/) | Human gene-level P values. The main graph retains P at most 0.0001. The tie-break order is the ascending gene P ranking supplied for each trait. |
| [Mouse Genome Informatics](https://www.informatics.jax.org/downloads/) | Mouse phenotype annotations and human-mouse orthology. Multiple orthologs are allowed. |
| [STRING v12.0](https://version-12-0.string-db.org/cgi/download) | Within-species protein interactions collapsed to gene-level edges for embedding. The archived RWR matrix preserves the original diagonal weights. |
| [CTD](https://ctdbase.org/downloads/) and [DisGeNET](https://www.disgenet.com/) | Separate gene lists for the human phenotypes. Use the historical phenotype matches, evidence filters and denominators to compare counts. |

**Trait selection.** UKB identifiers and labels used for evaluation are in [traits.csv](../counts/traits.csv). All 58 have counterparts in both evaluation databases. Use UKB identifiers for alignment. For example, G43 and 20002_1265 refer to different migraine phenotypes.

**Construction counts.** The human association input has 11,707 files for 4,475 identifiers. At gene P cutoffs of 0.001, 0.0001 and 0.00001, respectively, 11,707, 11,576 and 9,867 phenotype nodes retain incident edges. The main graph contains 18,936 human genes, 13,012 mouse genes, 10,221 retained mouse phenotypes and 13,483 human-mouse links.

**Study provenance.** The manuscript records MAGMA v1.10, MGI v6.22 (accessed September 2023) and STRING v12.0. These are manuscript labels. The archived matrices support verification of downstream graph construction. They do not establish the exact upstream MAGMA gene annotation window, genome build, LD reference panel, historical STRING filters, CTD and DisGeNET release and phenotype mapping settings, or the external HerGePred invocation. Direct downloads of current data should be treated as a new analysis. The external method inputs are described in [inputs.md](inputs.md).

**Evaluation.** At a cutoff K, divide matching entries by K for precision and by the full reference-list length for recall. Preserve repeated entries in the historical concatenated external lists. Counts represent agreement with these references. The mouse annotations used to assess enrichment also informed training, so independent experimental validation remains necessary.

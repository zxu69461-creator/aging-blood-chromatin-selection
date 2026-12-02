# Aging human blood selects for heterozygous loss of developmental chromatin regulators

Analysis code and per-gene results for the manuscript of the same title (Xu, Cheng, Chen, Luo, Guo, and Zhu; submitted to *The American Journal of Human Genetics*).

The study tests every gene for positive selection of truncating variants in blood. In gnomAD v4.1 exomes it compares each gene's low-allele-balance truncating singletons (a signature of somatic mosaicism) with the gene's own synonymous singletons and with genes of the same germline constraint, then checks the selected genes in gnomAD genomes, in genomes of single-stem-cell-derived hematopoietic colonies (Mitchell et al. 2022), and in patients with paired blood–tumor sequencing (MSK-CH, dN/dS), and splits the discovery exomes by UK Biobank membership.

## Contents

| Path | What it holds |
|---|---|
| `scripts/colab/` | Parsing of the gnomAD v4.1 sites VCFs into per-variant tables (run on cloud machines; allele-balance, depth and age histograms, LOFTEE, MANE Select) |
| `scripts/10`–`29` | The analyses, in run order (below) |
| `scripts/31_table_s1.py` | Table S1 of the manuscript |
| `scripts/32_class_enrichment.py` | Developmental-disorder and chromatin-complex genes against power-matched genes |
| `scripts/rdata/proj.py` | A minimal stand-in for the authors' provenance helper: results go to `db/tether.duckdb` and `db/parquet/` |
| `results/` | Per-gene and summary results as tab-separated tables |

## Analyses

| Script | Analysis | Results table |
|---|---|---|
| 12 | Per-gene allele-balance tables from the parsed sites files (exomes, genomes) | — |
| 14 | Calibrated gene test: truncating vs synonymous singletons below 0.35, offset by LOEUF decile; depth control; BH over genes with ≥ 5 truncating singletons | `exomes_calibrated_gene_tests`, `exomes_calibrated_summary` |
| 15 | Concordance with UK Biobank truncating dN/dS (Bernstein et al. 2024, supplementary tables) | — |
| 16, 27 | Genome replication, pooled and against 2,000 constraint-matched gene sets | `genomes_replication*` |
| 21, 22 | dNdScv on blood-specific calls in MSK-CH (blood VAF ≥ 2% and ≥ 3× tumor VAF) | `msk_ch_dndscv_bloodspecific` |
| 23, 24 | Mode of selection (missense vs truncating dN/dS, positions along the protein), clone architecture, second truncations, age, blood clones seen in tumor samples (deletions listed twice in the public file counted once) | `msk_selection_mode`, `msk_clone_architecture`, `msk_second_truncation`, `msk_age_slope_vs_canonical`, `msk_blood_clone_in_tumour` |
| 25, 29 | ClinVar pathogenic truncating alleles in gnomAD adults; clonal fraction per gene | `dd_gene_plof_clinvar_summary`, `exomes_clonal_share` |
| 26 | Carriers outside and inside UK Biobank, calibrated separately | `exomes_nonukb_split`, `exomes_nonukb_genes` |
| 28 | Per-gene depth control (carriers with ≥ 30 reads) and support outside allele balance; the 28 genes shown in the figures | `exomes_depth_robust` |
| 32 | Class enrichment against genes matched for LOEUF decile and number of truncating singletons | `class_enrichment_matched` |
| 33, 34 | dNdScv on the published coding mutations of single-stem-cell colony genomes; truncating observed/expected for gene sets against matched random sets, and per gene | `colony_geneset_truncating`, `colony_pergene_truncating` |

Scripts 10, 13, 17, 18, 19 and 25 hold supporting and exploratory analyses (established clonal hematopoiesis gene list, constraint, complex subunits, call extraction).

## Data

All inputs are public. Place them under `data/` and `raw/` in the repository root:

- gnomAD v4.1 exome and genome sites VCFs and constraint metrics: https://gnomad.broadinstitute.org
- MSK-CH (`msk_ch_2023`) and MSK-CHORD (`msk_chord_2024`) from cBioPortal: https://www.cbioportal.org
- Mitchell et al. 2022 (Nature) coding mutations of colony genomes: https://github.com/emily-mitchell/normal_haematopoiesis (5_dNdS/output/dnds_annotmuts_all.csv), placed under `raw/mitchell2022/`
- Bernstein et al. 2024 (Nat Genet) supplementary tables (UK Biobank dN/dS; established clonal hematopoiesis genes)
- ClinGen gene–disease validity and dosage curations: https://clinicalgenome.org; ClinVar variant summary: https://www.ncbi.nlm.nih.gov/clinvar/
- Complex Portal: https://www.ebi.ac.uk/complexportal; UCSC genomicSuperDups: https://genome.ucsc.edu; HGNC complete set

## Environment

Python 3.12 or later with `duckdb`, `numpy`, `pandas`, `scipy`, `statsmodels`, `openpyxl` (see `requirements.txt`); R 4.4 or later with `dndscv` and `GenomicRanges`. Run the scripts from the repository root, for example `python3 scripts/14_calibrated_tests.py exomes`.

## License

MIT (see `LICENSE`).

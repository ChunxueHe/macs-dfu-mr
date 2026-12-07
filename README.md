# macs-dfu-mr

GWAS of mild autonomous cortisol secretion and two-sample and drug-target Mendelian randomization analyses of diabetic foot ulcer

Analysis code for the Mendelian randomization analyses in:

**Mild Autonomous Cortisol Secretion and Diabetic Foot Ulcer: An Observational and Genetic Study**

The repository covers three components:

1. A whole-genome-sequencing GWAS of mild autonomous cortisol secretion (MACS) in the CONACSS cohort (PLINK 2.0, additive logistic model adjusted for age and the first five genetic principal components).
2. Two-sample MR of genetically predicted MACS on chronic ulcer of leg or foot (Million Veteran Program summary statistics, GWAS Catalog accession GCST90476218).
3. Drug-target MR of adrenal gland CYP11B1 (cortisol synthase) cis-eQTL expression (GTEx v10) on the same outcome, with replication against the FinnGen R13 L12_ULCERLOWLIMB endpoint.

## Repository layout

```
config/project_config.R             Central paths, parameters, and shared checks
requirements.R                      One-time package installation
scripts/00_generate_macs_gwas.sh    PLINK2 QC and covariate-adjusted GWAS
scripts/00_common_helpers.R         Shared R functions
scripts/01_prepare_macs_gwas.R      MACS exposure preparation and LD clumping
scripts/02_prepare_gtex_cyp11b1.R   GTEx adrenal CYP11B1 eQTL preparation and LD clumping
scripts/03_run_macs_to_ulcer_mr.R   Primary MR: MACS -> GCST90476218
scripts/04_run_cyp11b1_to_ulcer_mr.R  Drug-target MR: CYP11B1 -> GCST90476218
scripts/06_run_cyp11b1_to_finngen_ulcer_mr.R  FinnGen R13 replication
scripts/07_plot_cyp11b1_forest.R    Per-SNP Wald ratio and IVW forest plots
scripts/run_pipeline.R              Pipeline driver (runs steps 1-7 after step 0)
input/README.md                     Expected input files and access notes
LICENSE                             MIT license
CITATION.cff                        Citation metadata
```

## Key parameters

| Parameter | Value |
| --- | --- |
| MACS instrument threshold | P < 5e-8 |
| GTEx cis-eQTL threshold | P < 5e-5 |
| GTEx minor-allele sample count | ma_samples >= 50 |
| LD clumping | r2 = 0.6, window 10,000 kb, local 1000 Genomes EUR panel |
| MR primary estimate | Inverse-variance weighted |
| Sensitivity estimators | MR-Egger, weighted median, simple mode, weighted mode |
| Genome build | GRCh38 (variants mapped to dbSNP155 rsIDs) |

## Requirements

- PLINK 2.0 (for the GWAS and for `ieugwasr::ld_clump`; PLINK 1.9 binary for clumping is set in `PATHS$plink_bin`)
- R >= 4.2 with packages: `data.table`, `TwoSampleMR`, `ieugwasr`, `arrow`, `dplyr`, `GenomicRanges`, `BSgenome`, `SNPlocs.Hsapiens.dbSNP155.GRCh38`, `forestploter`
- A local 1000 Genomes EUR reference panel in PLINK bed/bim/fam format for LD clumping

## Inputs

- Individual-level CONACSS WGS data (PLINK pgen/pvar/psam, phenotype and covariate files). These data cannot be shared publicly; see the Data availability statement in the manuscript.
- GTEx v10 adrenal gland significant eQTL pairs and eGenes table (https://gtexportal.org).
- GWAS Catalog GCST90476218 summary statistics (https://www.ebi.ac.uk/gwas/).
- FinnGen R13 L12_ULCERLOWLIMB summary statistics (https://r13.finngen.fi).

Edit `config/project_config.R` so that `PATHS` points to the local copies of these files before running.

## Running

```bash
# Step 0: GWAS (requires individual-level data)
bash scripts/00_generate_macs_gwas.sh

# Steps 1-7: instrument preparation, MR, replication, and figures
Rscript scripts/run_pipeline.R
```

Outputs are written to `intermediate/`, `results/`, and `logs/`. Each script writes a `sessionInfo` log to `logs/`.

## Citation

If you use this code, please cite the associated manuscript (see `CITATION.cff`).

## License

This project is released under the MIT license. See `LICENSE`.

## Contact

Jinbo Hu (hujinbo@cqmu.edu.cn), The First Affiliated Hospital of Chongqing Medical University.

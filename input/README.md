# Input files

Raw input data are not distributed with this repository. Place the following
files in the layout below before running the pipeline. All paths are also
listed in `config/project_config.R`.

```
input/
  macs_wgs/
    CY_CS.pgen                        CONACSS WGS genotypes (PLINK2 pgen)
    CY_CS.pvar
    CY_CS.psam
    pheno.txt                         Phenotype table (FID, IID, MACS status)
    covar_full_1col.txt               Covariates: age, PC1-PC5
  gtex/
    Adrenal_Gland.v10.signif_pairs.parquet   GTEx v10 adrenal eQTL pairs
    Adrenal_Gland.v10.egenes.txt.gz          GTEx v10 adrenal eGenes
  outcomes/
    GCST90476218.tsv                  MVP chronic ulcer of leg or foot (GWAS Catalog)
    finngen_R13_L12_ULCERLOWLIMB.tsv  FinnGen R13 L12_ULCERLOWLIMB summary statistics
reference/
  LD/EUR.bed, EUR.bim, EUR.fam        Local 1000 Genomes EUR panel for LD clumping
```

Access notes:

- Individual-level CONACSS WGS data are not publicly available because of
  participant privacy and ethics restrictions; they are available from the
  corresponding author on reasonable request, subject to institutional
  approval.
- GTEx v10 data: https://gtexportal.org
- GCST90476218: https://www.ebi.ac.uk/gwas/
- FinnGen R13 summary statistics: https://www.finngen.fi

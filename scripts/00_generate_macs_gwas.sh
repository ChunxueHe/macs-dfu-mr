#!/usr/bin/env bash
# ============================================================================
# 00_generate_macs_gwas.sh
#
# Run the local MACS whole-genome-sequencing GWAS with PLINK2 on Linux.
#
# Required relative inputs:
#   input/macs_wgs/CY_CS.pgen
#   input/macs_wgs/CY_CS.pvar
#   input/macs_wgs/CY_CS.psam
#   input/macs_wgs/pheno.txt
#   input/macs_wgs/covar_full_1col.txt
#
# The PLINK2 executable is read from PLINK2_BIN, or from the system PATH as
# 'plink2'. The script writes to gwas_reproduction/ and does not overwrite the
# input files.
# ============================================================================

set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PLINK2_BIN="${PLINK2_BIN:-plink2}"
PFILE="${PROJECT_ROOT}/input/macs_wgs/CY_CS"
PHENO="${PROJECT_ROOT}/input/macs_wgs/pheno.txt"
COVAR="${PROJECT_ROOT}/input/macs_wgs/covar_full_1col.txt"
OUT="${PROJECT_ROOT}/gwas_reproduction"

for required_file in \
  "${PFILE}.pgen" \
  "${PFILE}.pvar" \
  "${PFILE}.psam" \
  "${PHENO}" \
  "${COVAR}"; do
  if [[ ! -f "${required_file}" ]]; then
    echo "Required input does not exist: ${required_file}" >&2
    exit 1
  fi
done

if ! command -v "${PLINK2_BIN}" >/dev/null 2>&1 && [[ ! -x "${PLINK2_BIN}" ]]; then
  echo "PLINK2 was not found. Set PLINK2_BIN or add plink2 to PATH." >&2
  exit 1
fi

mkdir -p "${OUT}"

# Variant/sample QC: MAF 0.01, per-variant missingness 0.05, HWE P 1e-6,
# per-sample missingness 0.05.
"${PLINK2_BIN}" \
  --pfile "${PFILE}" \
  --pheno "${PHENO}" \
  --pheno-name PHENO \
  --maf 0.01 \
  --geno 0.05 \
  --hwe 1e-6 \
  --mind 0.05 \
  --make-pgen \
  --out "${OUT}/CY_CS_QC" \
  --threads "${PLINK2_THREADS:-8}"

# Additive logistic GWAS adjusted for age and the first five genetic principal
# components. Covariates are variance-standardized by PLINK2.
"${PLINK2_BIN}" \
  --pfile "${OUT}/CY_CS_QC" \
  --glm \
  --covar "${COVAR}" \
  --covar-name age,PC1,PC2,PC3,PC4,PC5 \
  --covar-variance-standardize \
  --out "${OUT}/CY_CS_GWAS" \
  --threads "${PLINK2_THREADS:-8}"

echo "MACS GWAS completed: ${OUT}/CY_CS_GWAS.PHENO.glm.logistic.hybrid"

#!/bin/bash
# Run the LFMM2 analyses (R package LEA) for teosinte and maize.
# Intended for the HPC cluster where the project conda environment (R + LEA)
# is installed; run from the repository root on a compute node, e.g.
#   srun --nodes=1 --ntasks=1 --mem=8g --time=1:00:00 --pty bash
#   bash analysis/run_lfmm2.sh maize_te
# The SNP matrices (data/snp_matrix_*.tsv) are not in the repository; build them
# first with scripts/shared/build_snp_matrix.py (see the reproduction steps in
# README.md).  The two R scripts write data/tables/TableS5.tsv and TableS7.tsv.
set -euo pipefail
ENV="${1:-maize_te}"
# Use the project conda environment when one is available, otherwise whatever
# Rscript is already on PATH (a module, a system R or renv all work).
module load mamba 2>/dev/null || module load anaconda 2>/dev/null || true
ENVPATH=""
if command -v conda >/dev/null 2>&1; then
  ENVPATH="$( { conda env list 2>/dev/null || true; } | awk -v e="$ENV" '$1==e{print $NF}')"
fi
RS="${ENVPATH:+$ENVPATH/bin/}Rscript"
command -v "$RS" >/dev/null 2>&1 || { echo "Rscript not found; load an R module or create the environment in scripts/teosinte/environment.yml"; exit 1; }
for f in data/snp_matrix_teosinte.tsv data/snp_matrix_maize.tsv \
         data/te_teosinte/te_freq_matrix.tsv data/te_maize/te_freq_matrix.tsv; do
  [[ -f "$f" ]] || { echo "missing input: $f"; exit 1; }
done
"$RS" -e 'if(!requireNamespace("LEA",quietly=TRUE)) stop("LEA is not installed in this environment"); cat("LEA", as.character(packageVersion("LEA")), "\n")'
"$RS" analysis/12_lfmm2_teosinte.R
"$RS" analysis/16_lfmm2_maize.R

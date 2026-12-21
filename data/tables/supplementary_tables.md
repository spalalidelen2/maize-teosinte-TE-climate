# Supplementary tables

Values are produced by the scripts named in each caption. Tables S1 and S2 are written by their
scripts, Tables S5 and S7 by the two LFMM2 R scripts, and the values in Tables S3, S4, S6 and S8 can
be re-checked against freshly computed ones with `python3 analysis/25_verify_tables.py`. The tables
are provided as
`TableS1_population_metadata.tsv`, `TableS2_maize_population_metadata.tsv` and
`TableS3.tsv` to `TableS8.tsv` in this directory.

**Table S1** (`analysis/21_tableS1_teosinte.py`). Sampling localities and summary statistics of
the 17 Zea mays ssp. mexicana populations. Columns: population; latitude; longitude; elevation
(SRTM 30 m); number of individuals; pooled sequencing coverage; mean annual temperature (bio1);
annual precipitation (bio12); mean genome-wide maize-ancestry proportion. Rows ordered by
increasing temperature.

**Table S2** (`analysis/22_tableS2_maize.py`). Sampling localities and summary statistics of the
14 sympatric Zea mays ssp. mays populations (126 individuals in 129 sequencing runs), which were
sampled at 14 of the 17 localities of Table S1. Columns as in Table S1, except that the final column is the mean genome-wide
mexicana-introgression proportion (K3 admixture).

**Table S3** (`analysis/06_snp_noisematch.py`). Noise-matched SNP control, teosinte. SNP
frequencies were degraded to TE-like measurement (10-fold binomial resampling and a 0.20
detection floor) and the partial RDA (bio1, conditioned on ancestry) and the per-locus FDR test
re-run over 20 replicates. Columns: SNP data; RDA F; RDA p (median over replicates); replicates
with p < 0.05; per-locus FDR < 0.05 SNPs (median). The reference rows are the undegraded SNPs and
the fully observed TE insertions, both quoted from the main contrast of
`analysis/08_contrast_under_structure.py` so that they match the values reported in the text.

**Table S4** (`analysis/08_contrast_under_structure.py`, `analysis/07_structure_lambda.py`).
Partial RDA (pseudo-F) of temperature (bio1) on each teosinte frequency
matrix under three conditioning schemes; 1,999 permutations for the SNP columns, 4,999 for the
TE column and 999 for each count-matched subset. Background structure axes (bgPC1, bgPC2) are the leading
principal components of the SNP matrix with the chr9:120 to 150 Mb region excluded. The SNP
count-matched column is the mean p of five random 2,871-SNP subsets. lambda_GC is the genomic
inflation factor of the per-locus SNP test (permuted-phenotype calibration 0.92).

**Table S5** (`analysis/12_lfmm2_teosinte.R`). LFMM2 (LEA) of the teosinte SNP and TE frequency
matrices on temperature, K = 1 to 5 latent factors, genomic-control calibration; SNPs filtered to
the 78,258 loci with among-population variance. GIF, genomic inflation factor.

**Table S6** (`analysis/14_maize_noisematch.py`). Noise-matched SNP control, maize. SNP
frequencies were degraded to maize-TE measurement quality (8-fold binomial resampling and a 0.20
detection floor, which on an 8-fold grid leaves 0.25 as the lowest retained frequency and so matches the maize TE data) and the unconditioned RDA on temperature re-run over 20 replicates.

**Table S7** (`analysis/16_lfmm2_maize.R`). LFMM2 (LEA) of the maize SNP and TE frequency
matrices on temperature, K = 1 to 5 latent factors, genomic-control calibration. GIF, genomic
inflation factor; min p, the smallest p-value across loci at that K. The script writes this file
directly.

**Table S8** (`analysis/13_maize_gea.py`). Partial RDA (pseudo-F, 1,999 permutations for the tabulated columns and 999 for each count-matched subset) of
temperature on the maize TE and SNP frequency matrices under three conditioning schemes;
covariate is mexicana introgression. The SNP count-matched column is the mean p of five random
subsets matched to the maize TE locus count.

"""Check the supplementary tables against freshly computed values.

Tables S3 to S8 are written by hand from the output of the analysis scripts, so
nothing otherwise guarantees that the numbers in them still match the code.
This script recomputes the values it can and compares them cell by cell,
allowing only for the rounding used in each table.

  python3 analysis/25_verify_tables.py          fast checks only (Tables S4, S8
                                                and the reference rows of S3, S6)
  python3 analysis/25_verify_tables.py --full   also re-runs the 20-replicate
                                                degradation controls (slow:
                                                06_snp_noisematch.py takes about
                                                20 minutes, 14 about 2)

Tables S5 and S7 come from the LFMM2 R scripts and cannot be checked here; run
analysis/run_lfmm2.sh, which writes them directly.
"""
import sys
import numpy as np
from common import (SNPMatrix, TEMatrix, climate, teosinte_ancestry, maize_introgression,
                    env_vectors, rda1, perlocus_p, bh_fdr, lambda_gc, read_tsv, TABLES)

FULL = "--full" in sys.argv
ok_all = True


def check(table, row, column, expected, got):
    """Compare one cell, allowing for the rounding shown in the table."""
    global ok_all
    try:
        exp = float(expected)
    except ValueError:
        print("    %-52s %-22s skipped (%s)" % (row, column, expected))
        return
    decimals = len(expected.split(".")[1]) if "." in expected else 0
    tol = 0.5 * 10 ** (-decimals) + 1e-12
    good = abs(exp - got) <= tol
    ok_all &= good
    print("    %-52s %-22s table %-8s computed %-10.5g %s"
          % (row, column, expected, got, "ok" if good else "MISMATCH"))


def load(name):
    header, rows = read_tsv(TABLES / name)
    return header, {r[0]: dict(zip(header[1:], r[1:])) for r in rows}


print("=" * 100)
print("Table S4: SNP versus TE contrast under matched structure control (teosinte)")
print("=" * 100)
snp = SNPMatrix("teosinte")
pops = snp.pops
te = TEMatrix("teosinte")
Yte = te.reorder(pops)[:, te.clean]
clim = climate()
bio1, lat, lon = env_vectors(pops, clim)
anc = np.array([teosinte_ancestry()[p] for p in pops])
bg = snp.background_pcs(k=2)
blk = snp.chr9_block
schemes = [("Maize ancestry", anc.reshape(-1, 1)),
           ("Ancestry + background structure (bgPC1 + bgPC2)", np.column_stack([anc, bg])),
           ("Ancestry + geography (latitude + longitude)", np.column_stack([anc, lat, lon]))]
def count_matched(Y, x, Z, n_sub, reps=5, seed=3):
    """The count-matched SNP control.

    Note that the two source scripts match to different TE counts: 08 uses all
    2,871 polymorphic teosinte insertions, 13 uses the 1,265 fully observed
    maize insertions.  Each call below passes the count its own script uses.
    """
    rng = np.random.default_rng(seed)
    ps = [rda1(Y[:, rng.choice(Y.shape[1], n_sub, replace=False)], x, Z,
               nperm=999, seed=rng.integers(1e6))[1] for _ in range(reps)]
    return float(np.mean(ps))


hdr, s4 = load("TableS4.tsv")
for label, Z in schemes:
    row = s4[label]
    Fa, pa = rda1(snp.Y, bio1, Z)
    Fc, pc = rda1(snp.Y[:, blk], bio1, Z)
    Ft, pt = rda1(Yte, bio1, Z, nperm=4999)
    check("TableS4", label, "SNP_genome_wide_F", row["SNP_genome_wide_F"], Fa)
    check("TableS4", label, "SNP_genome_wide_p", row["SNP_genome_wide_p"], pa)
    check("TableS4", label, "SNP_chr9_F", row["SNP_chr9_120_150Mb_F"], Fc)
    check("TableS4", label, "SNP_chr9_p", row["SNP_chr9_120_150Mb_p"], pc)
    check("TableS4", label, "TE_929_F", row["TE_929_F"], Ft)
    check("TableS4", label, "TE_929_p", row["TE_929_p"], pt)
    check("TableS4", label, "SNP_count_matched_p", row["SNP_count_matched_p"],
          count_matched(snp.Y, bio1, Z, te.Y.shape[1]))
    if row["lambda_GC_SNP"] != "NA":
        check("TableS4", label, "lambda_GC_SNP", row["lambda_GC_SNP"],
              lambda_gc(perlocus_p(snp.Y, bio1, Z)))
    print()

print("=" * 100)
print("Table S8: the same contrast in sympatric maize")
print("=" * 100)
tem = TEMatrix("maize")
mpops = tem.pops
snpm = SNPMatrix("maize")
Ysnp = snpm.reorder(mpops)
Ytem = tem.Y[:, tem.clean]
bio1m = np.array([clim[p]["bio1"] for p in mpops])
intro = maize_introgression()
A = np.array([intro[p][1] for p in mpops]).reshape(-1, 1)
bgm = snpm.background_pcs(k=2, pops=mpops)
blkm = snpm.chr9_block
schemes_m = [("Unconditioned", np.zeros((len(mpops), 0))),
             ("Mexicana introgression", A),
             ("Introgression + background structure (bgPC1 + bgPC2)", np.column_stack([A, bgm]))]
hdr, s8 = load("TableS8.tsv")
for label, Z in schemes_m:
    row = s8[label]
    Fa, pa = rda1(Ysnp, bio1m, Z)
    Fc, pc = rda1(Ysnp[:, blkm], bio1m, Z)
    Ft, pt = rda1(Ytem, bio1m, Z)
    check("TableS8", label, "SNP_genome_wide_F", row["SNP_genome_wide_F"], Fa)
    check("TableS8", label, "SNP_genome_wide_p", row["SNP_genome_wide_p"], pa)
    check("TableS8", label, "SNP_chr9_F", row["SNP_chr9_120_150Mb_F"], Fc)
    check("TableS8", label, "SNP_chr9_p", row["SNP_chr9_120_150Mb_p"], pc)
    check("TableS8", label, "TE_1265_F", row["TE_1265_F"], Ft)
    check("TableS8", label, "TE_1265_p", row["TE_1265_p"], pt)
    check("TableS8", label, "SNP_count_matched_p", row["SNP_count_matched_p"],
          count_matched(Ysnp, bio1m, Z, Ytem.shape[1]))
    print()

print("=" * 100)
print("Reference rows of Tables S3 and S6 (the degradation replicates need --full)")
print("=" * 100)
hdr, s3 = load("TableS3.tsv")
A_t = anc.reshape(-1, 1)
F, p = rda1(snp.Y, bio1, A_t)
check("TableS3", "Original (undegraded)", "RDA_F", s3["Original (undegraded)"]["RDA_F"], F)
check("TableS3", "Original (undegraded)", "RDA_p_median", s3["Original (undegraded)"]["RDA_p_median"], p)
check("TableS3", "Original (undegraded)", "Per_locus_FDR_0.05",
      s3["Original (undegraded)"]["Per_locus_FDR_0.05_SNPs_median"],
      (bh_fdr(perlocus_p(snp.Y, bio1, A_t)) < 0.05).sum())
ref = "Reference: TE fully observed (929)"
F, p = rda1(Yte, bio1, A_t, nperm=4999)
check("TableS3", ref, "RDA_F", s3[ref]["RDA_F"], F)
check("TableS3", ref, "RDA_p_median", s3[ref]["RDA_p_median"], p)
print()
hdr, s6 = load("TableS6.tsv")
none_m = np.zeros((len(mpops), 0))
F, p = rda1(Ysnp, bio1m, none_m)
check("TableS6", "Original (undegraded)", "RDA_F", s6["Original (undegraded)"]["RDA_F"], F)
check("TableS6", "Original (undegraded)", "RDA_p_median", s6["Original (undegraded)"]["RDA_p_median"], p)
refm = [k for k in s6 if k.startswith("Reference")][0]
F, p = rda1(Ytem, bio1m, none_m)
check("TableS6", refm, "RDA_F", s6[refm]["RDA_F"], F)
check("TableS6", refm, "RDA_p_median", s6[refm]["RDA_p_median"], p)

if FULL:
    print()
    print("=" * 100)
    print("Degradation replicates: re-running 06_snp_noisematch.py and 14_maize_noisematch.py")
    print("=" * 100)
    import subprocess
    from pathlib import Path
    here = Path(__file__).resolve().parent
    for script in ("06_snp_noisematch.py", "14_maize_noisematch.py"):
        print("\n--- %s ---" % script)
        subprocess.run([sys.executable, str(here / script)], check=True)
    print("\nCompare the medians printed above with the degraded rows of Tables S3 and S6.")

print()
print("=" * 100)
print("all checked cells match the tables" if ok_all else "SOME CELLS DO NOT MATCH, see above")
print("Tables S5 and S7 are written by the LFMM2 R scripts; run analysis/run_lfmm2.sh to refresh them.")
print("=" * 100)
sys.exit(0 if ok_all else 1)

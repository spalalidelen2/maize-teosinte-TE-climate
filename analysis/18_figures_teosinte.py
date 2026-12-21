"""Teosinte figures: Fig. 2 (TE resource), Fig. 3 (SNP versus TE association and
its dependence on population structure) and Fig. S2 (RDA framework).
Figure 1 is produced by 23_snp_pca.py."""
from collections import Counter
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import (TEMatrix, SNPMatrix, climate, climate_pcs, teosinte_ancestry, env_vectors,
                    resid, rda1, perlocus_p, lambda_gc, FIGURES)

plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150})
clim = climate()
anc = teosinte_ancestry()

te = TEMatrix("teosinte")
bio1_t = env_vectors(te.pops, clim)[0]
anc_t = np.array([anc[p] for p in te.pops])
Ytec = te.Y[:, te.clean]

snp = SNPMatrix("teosinte")
bio1_s, _, _ = env_vectors(snp.pops, clim)
PC_s, _ = climate_pcs(snp.pops, clim)
anc_s = np.array([anc[p] for p in snp.pops])

p_te = perlocus_p(Ytec, bio1_t, anc_t.reshape(-1, 1))
p_snp = perlocus_p(snp.Y, bio1_s, anc_s.reshape(-1, 1))
print("per-locus minimum p: SNP %.2g, TE %.2g" % (p_snp.min(), p_te.min()))

# Fig. 2: TE-insertion resource (order composition, frequency spectrum)
oco = Counter(te.order)
ks = ["LTR", "DNA", "MITE", "LINE"]
vs = [oco.get(k, 0) for k in ks]
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].bar(ks, vs, color=["#34495e", "#16a085", "#e67e22", "#8e44ad"], edgecolor="k")
for i, v in enumerate(vs):
    ax[0].text(i, v + 15, str(v), ha="center", fontsize=9)
ax[0].set_ylabel("Polymorphic insertions")
ax[0].set_title("A", loc="left", fontweight="bold")
af = Ytec.flatten()
af = af[af > 0]
ax[1].hist(af, bins=30, color="#34495e", edgecolor="w")
ax[1].set_xlabel("Per-population insertion frequency")
ax[1].set_ylabel("Count")
ax[1].set_title("B", loc="left", fontweight="bold")
plt.tight_layout()
plt.savefig(FIGURES / "Fig2_TE_landscape.png", bbox_inches="tight")
plt.close()


# Fig. 3: per-locus association with temperature, and its dependence on structure.
# Panel A contrasts SNPs and TE insertions under the ancestry-only model used
# throughout the paper.  Panel B adds the two background-structure axes of
# Table S4 to the SNP test, showing that the SNP inflation is collinear with
# structure along the cline while the TE null is unchanged by the conditioning.
def qq(p):
    p = np.sort(p)
    m = len(p)
    return -np.log10((np.arange(1, m + 1) - 0.5) / m), -np.log10(np.clip(p, 1e-300, 1))


bg_s = snp.background_pcs(k=2)
Z_struct = np.column_stack([anc_s, bg_s])
p_snp_struct = perlocus_p(snp.Y, bio1_s, Z_struct)
Yte_struct = te.reorder(snp.pops)[:, te.clean]
p_te_struct = perlocus_p(Yte_struct, bio1_s, Z_struct)
lam = {"snp": lambda_gc(p_snp), "snp_struct": lambda_gc(p_snp_struct),
       "te": lambda_gc(p_te), "te_struct": lambda_gc(p_te_struct)}
print("lambda_GC  SNP | ancestry %.2f -> | ancestry + bgPC1 + bgPC2 %.2f" % (lam["snp"], lam["snp_struct"]))
print("lambda_GC  TE  | ancestry %.2f -> | ancestry + bgPC1 + bgPC2 %.2f" % (lam["te"], lam["te_struct"]))

fig, ax = plt.subplots(1, 2, figsize=(10, 4.8))
series_a = [(p_snp, "#c0392b", 6, 0.5, "SNPs (n = %s)" % format(len(p_snp), ",")),
            (p_te, "#7f8c8d", 16, 0.85, "TE insertions (n = %s)" % format(len(p_te), ","))]
series_b = [(p_snp, "#c0392b", 6, 0.35, "SNPs | ancestry ($\lambda_{GC}$ = %.2f)" % lam["snp"]),
            (p_snp_struct, "#2980b9", 6, 0.5, "SNPs | ancestry + structure ($\lambda_{GC}$ = %.2f)" % lam["snp_struct"]),
            (p_te_struct, "#7f8c8d", 16, 0.85, "TE insertions | ancestry + structure ($\lambda_{GC}$ = %.2f)" % lam["te_struct"])]
for a, series, letter in [(ax[0], series_a, "A"), (ax[1], series_b, "B")]:
    for p, colour, size, alpha, label in series:
        ex, oy = qq(p)
        a.scatter(ex, oy, s=size, c=colour, alpha=alpha, label=label)
    lim = max(a.get_xlim()[1], a.get_ylim()[1])
    a.plot([0, lim], [0, lim], "k--", lw=1)
    a.set_xlabel("Expected $-\log_{10}(p)$")
    a.set_ylabel("Observed $-\log_{10}(p)$")
    a.legend(frameon=False, fontsize=7.5, loc="upper left")
    a.set_title(letter, loc="left", fontweight="bold")
plt.tight_layout()
plt.savefig(FIGURES / "Fig3_QQ_SNP_vs_TE.png", bbox_inches="tight")
plt.close()


# Fig. S2: RDA ordination of SNPs and significance of the three tests
def rda_sites(Y, X, Z):
    Yr, Xr = resid(Y, Z), resid(X, Z)
    B = np.linalg.lstsq(Xr, Yr, rcond=None)[0]
    U, S, _ = np.linalg.svd(Xr @ B, full_matrices=False)
    return U[:, :2] * S[:2]


A_s = anc_s.reshape(-1, 1)
sites = rda_sites(snp.Y, PC_s[:, :2], A_s)
# p-values as reported in the text (positive control, 02_teosinte_snp_rda.py) and
# in Table S4 (08_contrast_under_structure.py: SNP and TE rows re-ordered to the SNP matrix)
Yte_s = te.reorder(snp.pops)[:, te.clean]
tests = [("SNP~ancestry\n(pos.control)", rda1(snp.Y, anc_s, None, nperm=4999)[1]),
         ("SNP~climate", rda1(snp.Y, bio1_s, A_s, nperm=1999)[1]),
         ("TE~climate", rda1(Yte_s, bio1_s, A_s, nperm=1999)[1])]
print("RDA p-values shown in Fig. S2B:", [(t[0].split("\n")[0], round(t[1], 4)) for t in tests])
fig, ax = plt.subplots(1, 2, figsize=(10, 4.3))
sc = ax[0].scatter(sites[:, 0], sites[:, 1], c=bio1_s, s=115, cmap="RdYlBu_r", edgecolor="k", lw=0.5)
for i, p in enumerate(snp.pops):
    ax[0].annotate(p.replace("_", " "), (sites[i, 0], sites[i, 1]), textcoords="offset points", xytext=(0, 9), ha="center", fontsize=6, alpha=0.85)
ax[0].set_xlabel("RDA1")
ax[0].set_ylabel("RDA2")
ax[0].set_title("A", loc="left", fontweight="bold")
plt.colorbar(sc, ax=ax[0], label="bio1 (°C)")
labels = [t[0] for t in tests]
pv = [t[1] for t in tests]
ax[1].bar(labels, [-np.log10(x) for x in pv], color=["#2980b9", "#27ae60", "#7f8c8d"], edgecolor="k")
ax[1].axhline(-np.log10(0.05), ls="--", c="r", lw=1)
ax[1].set_ylabel("$-\\log_{10}(p)$ (RDA, bio1)")
ax[1].set_title("B", loc="left", fontweight="bold")
for i, x in enumerate(pv):
    ax[1].text(i, -np.log10(x) + 0.05, "p=%.4g" % x, ha="center", fontsize=8)
ax[1].text(2.05, -np.log10(0.05) + 0.05, "p=0.05", color="r", fontsize=8)
plt.tight_layout()
plt.savefig(FIGURES / "FigS2_RDA_contrast.png", bbox_inches="tight")
plt.close()
print("written Fig2, Fig3, FigS2 to", FIGURES)

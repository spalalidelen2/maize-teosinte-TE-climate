"""Population structure of the teosinte SNP data and its relation to temperature.

Principal-component analysis of the genome-wide SNP allele-frequency matrix
(populations x SNPs, loci centred and loci without among-population variance
removed), reporting the variance explained by each axis and the correlation of
the leading axes with mean annual temperature, maize ancestry, latitude and
longitude.  Produces Figure 1: (A) the sampling localities and
(B) the SNP ordination, one point per population coloured by mean annual
temperature.  The chr9:120-150 Mb candidate region is excluded in a second,
control ordination to show the structure is not driven by that single region.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from common import SNPMatrix, climate, climate_pcs, teosinte_ancestry, env_vectors, FIGURES

plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150})
snp = SNPMatrix("teosinte")
pops = snp.pops
clim = climate()
bio1, lat, lon = env_vectors(pops, clim)
anc = np.array([teosinte_ancestry()[p] for p in pops])


def snp_pca(Y, k=4):
    """Centred PCA of a populations x loci frequency matrix.

    Loci without among-population variance are dropped; each locus is centred
    on its mean frequency across populations.  Returns the population scores,
    the fraction of variance explained by each axis, and the number of loci.
    """
    keep = Y.std(0) > 1e-9
    X = Y[:, keep]
    Xc = X - X.mean(0)
    U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
    ve = S ** 2 / (S ** 2).sum()
    return U[:, :k] * S[:k], ve[:k], keep.sum()


scores, ve, nloci = snp_pca(snp.Y)
print("SNP PCA on %d of %d loci with among-population variance" % (nloci, snp.Y.shape[1]))
print("variance explained: " + ", ".join("PC%d %.1f%%" % (i + 1, v * 100) for i, v in enumerate(ve)))

r_pc1 = stats.pearsonr(scores[:, 0], bio1)
print("\ncorrelation of the leading SNP axes with environment and ancestry")
print("%-6s %10s %10s %10s %10s" % ("axis", "bio1", "ancestry", "latitude", "longitude"))
for i in range(3):
    r = [stats.pearsonr(scores[:, i], v) for v in (bio1, anc, lat, lon)]
    print("%-6s %10s %10s %10s %10s" % ("PC%d" % (i + 1),
          *["%+.2f (p=%.3g)" % (x[0], x[1]) for x in r]))

# the same ordination with the chr9 candidate region removed.  The axis that
# tracks temperature can move between PC1 and PC2, so compare the strongest
# temperature correlation among the leading axes rather than PC1 alone.
scores_nochr9, ve_nochr9, n_nochr9 = snp_pca(snp.Y[:, ~snp.chr9_block])
print("\nwithout the chr9:120-150 Mb region (%d loci): " % n_nochr9
      + ", ".join("PC%d %.1f%%" % (i + 1, v * 100) for i, v in enumerate(ve_nochr9)))
for label, sc_, ve_ in [("all loci", scores, ve), ("chr9 region excluded", scores_nochr9, ve_nochr9)]:
    rs = [abs(stats.pearsonr(sc_[:, i], bio1)[0]) for i in range(3)]
    best = int(np.argmax(rs))
    print("  %-22s |r(PC, bio1)|: " % label
          + ", ".join("PC%d %.2f" % (i + 1, r) for i, r in enumerate(rs))
          + "  -> strongest on PC%d (%.1f%% of variance)" % (best + 1, ve_[best] * 100))

print("\npopulations ordered along SNP PC1")
for i in np.argsort(scores[:, 0]):
    print("  %-18s PC1 = %+8.2f  bio1 = %4.1f  maize ancestry = %.3f" % (pops[i].replace("_", " "), scores[i, 0], bio1[i], anc[i]))

# climate PCA, reported for comparison with the SNP ordination
PC_clim, ve_clim = climate_pcs(pops, clim)
print("\nfor comparison, climate PCA: PC1 %.0f%%, PC2 %.0f%%; r(climate PC1, bio1) = %+.2f"
      % (ve_clim[0] * 100, ve_clim[1] * 100, stats.pearsonr(PC_clim[:, 0], bio1)[0]))

fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
ax[0].scatter(lon, lat, c=bio1, s=95, cmap="RdYlBu_r", edgecolor="k", lw=0.5, vmin=bio1.min(), vmax=bio1.max())
ax[0].set_xlabel("Longitude (°)")
ax[0].set_ylabel("Latitude (°)")
ax[0].set_title("A", loc="left", fontweight="bold")
sc2 = ax[1].scatter(scores[:, 0], scores[:, 1], c=bio1, s=95, cmap="RdYlBu_r", edgecolor="k", lw=0.5,
                    vmin=bio1.min(), vmax=bio1.max())
ax[1].set_xlabel("SNP PC1 (%.1f%%)" % (ve[0] * 100))
ax[1].set_ylabel("SNP PC2 (%.1f%%)" % (ve[1] * 100))
ax[1].set_title("B", loc="left", fontweight="bold")
ax[1].text(0.03, 0.03, ("r(PC1, bio1) = %+.2f\np = %.3f" % r_pc1).replace("-", "\u2212"),
           transform=ax[1].transAxes, fontsize=8, va="bottom")
plt.tight_layout(rect=[0, 0, 0.92, 1])
cax = fig.add_axes([0.94, 0.17, 0.015, 0.68])
plt.colorbar(sc2, cax=cax, label="Mean annual temperature (°C)")
plt.savefig(FIGURES / "Fig1_climate_gradient.png", bbox_inches="tight")
plt.close()
print("\nwritten", FIGURES / "Fig1_climate_gradient.png")

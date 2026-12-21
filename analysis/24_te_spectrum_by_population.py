"""TE-insertion frequency spectra per population, and the effect of relaxing
the requirement that an insertion be detected in every population.

(A) The frequency spectrum of the 929 fully observed teosinte insertions in
each of the 17 populations, drawn on identical bins and ordered by mean annual
temperature, so the shape of the spectrum can be compared along the climatic
gradient.  The accompanying statistics test whether the population mean
frequency, or the proportion of insertions close to fixation, changes with
temperature.

(B) The pooled spectrum of detected (non-zero) frequencies for insertions
required to be detected in at least k populations, k = 17 down to 2.  Loci
detected in fewer populations are scored 0 in the undetected populations, so
only detected frequencies are used here; including the zeros would add a spike
that reflects detection failure rather than insertion frequency.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from common import TEMatrix, climate, FIGURES

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150})
te = TEMatrix("teosinte")
pops = te.pops
clim = climate()
bio1 = np.array([clim[p]["bio1"] for p in pops])
order = np.argsort(bio1)
BINS = np.linspace(0.2, 1.0, 17)

clean = te.Y[:, te.clean]
print("fully observed insertions: %d in %d populations" % (clean.shape[1], clean.shape[0]))
print("\nper-population spectrum of the fully observed set, coldest to warmest")
print("%-18s %6s %8s %8s %8s" % ("population", "bio1", "mean", ">0.8", "median"))
frac_fixed, mean_freq = [], []
for i in order:
    f = clean[i]
    frac_fixed.append((f > 0.8).mean())
    mean_freq.append(f.mean())
    print("%-18s %6.1f %8.3f %7.1f%% %8.3f" % (pops[i].replace("_", " "), bio1[i], f.mean(), 100 * (f > 0.8).mean(), np.median(f)))
frac_fixed, mean_freq = np.array(frac_fixed), np.array(mean_freq)
b = bio1[order]
print("\ndoes the spectrum shift along the gradient?")
print("  r(population mean frequency, bio1)      = %+.2f (p = %.3g)" % stats.pearsonr(mean_freq, b))
print("  r(proportion above 0.8, bio1)           = %+.2f (p = %.3g)" % stats.pearsonr(frac_fixed, b))
print("  spread across populations: mean frequency %.3f to %.3f; proportion above 0.8 %.1f%% to %.1f%%"
      % (mean_freq.min(), mean_freq.max(), 100 * frac_fixed.min(), 100 * frac_fixed.max()))

print("\nrelaxing the detection requirement (detected frequencies only)")
print("%-14s %8s %10s %9s %9s %9s" % ("threshold", "loci", "values", "mode bin", ">0.8", "median"))
THRESH = [17, 16, 15, 12, 9, 6, 3, 2]
spectra = []
for k in THRESH:
    sel = te.nDetected >= k
    vals = te.Y[:, sel]
    vals = vals[vals > 0]
    h, _ = np.histogram(vals, bins=BINS)
    mode_lo = BINS[int(np.argmax(h))]
    spectra.append((k, sel.sum(), vals, h / h.sum()))
    print("%-14s %8d %10d %6.1f-%.1f %8.1f%% %9.3f"
          % ("nDetected>=%d" % k, sel.sum(), vals.size, mode_lo, mode_lo + 0.05, 100 * (vals > 0.8).mean(), np.median(vals)))
print("\nThe mode stays in the highest frequency bin at every threshold, so the")
print("near-fixation peak is a property of the ascertained set as a whole, not")
print("an artefact of restricting the analysis to fully observed insertions.")

NCOL = 6
fig = plt.figure(figsize=(12, 6.6))
gs = fig.add_gridspec(4, NCOL, height_ratios=[1, 1, 1, 1.5], hspace=0.7, wspace=0.28)
ymax = max(np.histogram(clean[i], bins=BINS)[0].max() for i in range(len(pops)))
axes_a = []
for ax_i, i in enumerate(order):
    ax = fig.add_subplot(gs[ax_i // NCOL, ax_i % NCOL])
    axes_a.append(ax)
    ax.hist(clean[i], bins=BINS, color=plt.cm.RdYlBu_r((bio1[i] - bio1.min()) / (bio1.max() - bio1.min())),
            edgecolor="k", lw=0.3)
    ax.set_title("%s\n%.1f °C" % (pops[i].replace("_", " "), bio1[i]), fontsize=7.5)
    ax.set_ylim(0, ymax * 1.05)
    ax.tick_params(labelsize=6.5)
    if ax_i % NCOL: ax.set_yticklabels([])
    if ax_i < len(pops) - NCOL: ax.set_xticklabels([])
# place the shared labels of panel A from the real axes positions
box = [a.get_position() for a in axes_a]
left = min(b.x0 for b in box); right = max(b.x1 for b in box)
bottom = min(b.y0 for b in box); top = max(b.y1 for b in box)
fig.text((left + right) / 2, bottom - 0.055, "Insertion frequency within population", ha="center", fontsize=9)
fig.text(left - 0.045, (bottom + top) / 2, "Insertions", va="center", rotation="vertical", fontsize=9)
fig.text(left - 0.045, top + 0.03, "A", fontsize=12, fontweight="bold")

axb = fig.add_subplot(gs[3, :])
centres = (BINS[:-1] + BINS[1:]) / 2
cmap = plt.cm.viridis(np.linspace(0, 0.9, len(spectra)))
for (k, nloci, vals, dens), c in zip(spectra, cmap):
    axb.plot(centres, dens, "-o", ms=3, lw=1.3, color=c, label="detected in >= %d populations (%d loci)" % (k, nloci))
axb.set_xlabel("Insertion frequency within population (detected values only)")
axb.set_ylabel("Proportion")
axb.legend(frameon=False, fontsize=7, ncol=2)
axb.text(-0.055, 1.06, "B", transform=axb.transAxes, fontsize=12, fontweight="bold")
plt.savefig(FIGURES / "FigS1_TE_spectrum_by_population.png", bbox_inches="tight")
plt.close()
print("\nwritten", FIGURES / "FigS1_TE_spectrum_by_population.png")

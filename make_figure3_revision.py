"""Figure 3 (revision): plasma endpoints, parameter uncertainty, time to steady state.
Reads results/systemic_endpoints.csv and results/uncertainty_samples.csv (run analysis_systemic.py and
analysis_uncertainty.py first). Output: figure3_revision.png"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans"})
BLUE, ORANGE, PURPLE, GREY = "#2a78d6", "#eb6834", "#7a4fa8", "#666666"

sysd = pd.read_csv("results/systemic_endpoints.csv")
unc = pd.read_csv("results/uncertainty_samples.csv")
unc = unc[unc.ok == 1]

fig, (axA, axB, axC) = plt.subplots(1, 3, figsize=(14.5, 4.4), gridspec_kw={"width_ratios": [1.1, 1.0, 1.0], "wspace": 0.95})

# ---- A: plasma AUC ratios, band = range over the nine zonation configurations ----
for perp, col, ls in [("rifampicin", BLUE, "-"), ("ketoconazole", ORANGE, "--")]:
    for metric, mk, lab in [("plasma_AUC_parent_ratio", "o", "parent"), ("plasma_AUC_metab_ratio", "s", "metabolite")]:
        g = sysd[sysd.perpetrator == perp].groupby("I_over_Ki")[metric]
        x = g.median().index.values
        med, lo, hi = g.median().values, g.min().values, g.max().values
        axA.fill_between(x, lo, hi, color=col, alpha=0.18, lw=0)
        axA.plot(x, med, ls, color=col, marker=mk, ms=5, mfc="white" if lab == "metabolite" else col, lw=1.5,
                 label=f"{perp}: {lab}")
axA.axhline(1, color="#333", lw=0.8)
axA.set_xscale("log"); axA.set_yscale("log")
axA.set_xlabel("[I]/Ki"); axA.set_ylabel("Plasma AUC ratio (inhibited / baseline)")
axA.legend(fontsize=7, frameon=False, loc="upper left")
axA.spines[["top", "right"]].set_visible(False)
axA.text(-0.22, 1.04, "A", transform=axA.transAxes, fontweight="bold", fontsize=12)
axA.set_title("line: median; band: range over the 9 zonation configurations", fontsize=7.5, color=GREY, style="italic", pad=4)

# ---- B: share of 1000 Latin-hypercube draws in which each claim holds ----
claims = [("C1", "Parent CV:PV follows\ntransporter zonation"), ("C2", "Metabolite CV:PV follows\nCYP zonation"),
          ("C3", "Flat transporter + pericentral CYP:\nopposing gradients"), ("C4", "Ketoconazole shifts parent CV:PV\nmore than rifampicin"),
          ("C5", "Ketoconazole lowers metabolite\nAUC more than rifampicin")]
n = len(unc)
vals = [unc[c].mean() * 100 for c, _ in claims]
ci = []
for c, _ in claims:
    k = unc[c].sum(); p = k / n; z = 1.96; d = 1 + z * z / n
    ctr = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    ci.append((100 * (ctr - h), 100 * (ctr + h)))
y = np.arange(len(claims))[::-1]
axB.barh(y, vals, color=PURPLE, alpha=0.85, height=0.55)
axB.errorbar(vals, y, xerr=[[v - c[0] for v, c in zip(vals, ci)], [c[1] - v for v, c in zip(vals, ci)]], fmt="none", ecolor="#222", lw=1, capsize=2)
for yy, v in zip(y, vals):
    axB.text(min(v, 100) + 1.2, yy + 0.33, f"{v:.1f}%", fontsize=7.5, va="center")
axB.set_yticks(y); axB.set_yticklabels([t for _, t in claims], fontsize=7.2)
axB.set_xlim(0, 112); axB.set_xticks([0, 25, 50, 75, 100])
axB.set_xlabel(f"Draws in which the claim holds (%), n = {n}")
axB.spines[["top", "right"]].set_visible(False)
axB.text(-0.80, 1.04, "B", transform=axB.transAxes, fontweight="bold", fontsize=12)

# ---- C: time for the CV:PV profile to settle (flat transporter, pericentral CYP) ----
bins = np.logspace(-0.5, 2.4, 22)
tp, tm = unc.t_ss_parent.dropna(), unc.t_ss_metab.dropna()
axC.hist(tp, bins=bins, color=BLUE, alpha=0.7, label=f"parent (median {tp.median():.1f})")
axC.hist(tm, bins=bins, color=PURPLE, alpha=0.5, label=f"metabolite (median {tm.median():.1f})")
axC.axvspan(10, 20, color="#999", alpha=0.18, lw=0)
axC.text(14, axC.get_ylim()[1] * 0.93, "10-20 min\n(base case)", ha="center", va="top", fontsize=7, color=GREY)
axC.set_xscale("log")
axC.set_xlabel("Time to settle within 2% of final CV:PV (model min)")
axC.set_ylabel("Number of draws")
axC.legend(fontsize=7.5, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.78))
axC.spines[["top", "right"]].set_visible(False)
axC.text(-0.20, 1.04, "C", transform=axC.transAxes, fontweight="bold", fontsize=12)

fig.suptitle("Figure 3. Plasma endpoints, parameter uncertainty and time to steady state", fontsize=11, y=1.03)
fig.savefig("figure3_revision.png", dpi=300, bbox_inches="tight")
print("saved figure3_revision.png")

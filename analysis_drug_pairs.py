"""
Revision analysis 3: do the model's plasma AUC ratios fall in the range seen for
real drug pairs?

This is a consistency check against reported clinical ratios, NOT a validation or
a fit. Nothing is tuned to the observed ratios. The only drug-specific input is the
fraction of the dose that is metabolized (fm_eff), and the model's parameters are
still the paper's illustrative ones.

For each hypothetical victim (defined only by fm_eff) the biliary rate KBILE is
solved so that the baseline fraction metabolized equals fm_eff, in each of the nine
transporter x CYP zonation configurations. Plasma AUC ratios are then computed for an
uptake inhibitor (rifampicin-type) and a CYP3A inhibitor (ketoconazole/itraconazole-type)
over a range of [I]/Ki, including a near-complete-inhibition limit ([I]/Ki = 1000).

fm_eff is the share of dose that ends up as metabolite:
    fm_eff = KEL_M * AUC_metabolite_plasma / dose          (metabolite leaves only by KEL_M)

Observed ratios used for comparison (see DRUG_PAIRS; verification status is stated there).

Usage:  python analysis_drug_pairs.py        (writes results/drug_pairs.csv, results/drug_pairs_summary.txt)
"""
import csv
import os
from multiprocessing import Pool

import numpy as np

import extended_model as E

ZON = ["pericentral", "flat", "periportal"]
CONFIGS = [(tr, cy) for tr in ZON for cy in ZON]
LEVELS = [1, 3, 10, 30, 100, 1000]       # [I]/Ki

# fm_eff is NOT fitted; it is taken from the literature value where one was found.
DRUG_PAIRS = [
    dict(victim="atorvastatin-like", fm_eff=0.68, fm_source="CYP3A4 contribution ratio 0.68 from a literature table (secondary, unverified)",
         perpetrator="rifampicin", obs=6.8, obs_text="6.8-fold AUC of atorvastatin acid, single 600 mg IV rifampicin dose (Lau 2007, Clin Pharmacol Ther 81:194; abstract seen via a database record, not the journal)"),
    dict(victim="atorvastatin-like", fm_eff=0.68, fm_source="as above",
         perpetrator="CYP3A inhibitor", obs=3.0, obs_text="about 3-fold AUC of atorvastatin acid with itraconazole (Kantola 1998); +150% (2.5-fold) in Mazzu 2000; itraconazole, not ketoconazole; abstracts only"),
    dict(victim="simvastatin-acid-like", fm_eff=0.90, fm_source="fm,CYP3A4 about 0.9 from a 2026 PBPK paper cited in the handoff note (unverified, paywalled)",
         perpetrator="CYP3A inhibitor", obs=19.0, obs_text="19-fold AUC of simvastatin acid with itraconazole (Neuvonen 1998); itraconazole, not ketoconazole; abstract only"),
]
# Rifampicin with simvastatin acid is deliberately excluded: the clinical effect reported is a large
# decrease from induction after repeated dosing, which this uptake-inhibition model cannot represent.

DOSE = 10.0
KEL_M = E.BASE["KEL_M"]


def plasma(tr, cy, kbile, **inh):
    t_end = 600.0
    while True:
        r = E.simulate(tr, cy, plasma=True, t_end=t_end, n_out=600, KBILE=kbile, **inh)
        if r["Cp_end_frac"] < 1e-3 or t_end > 20000:
            return r
        t_end *= 2


def fm_eff_of(tr, cy, kbile):
    r = plasma(tr, cy, kbile)
    return KEL_M * r["AUC_mp"] / DOSE, r


def solve_kbile(tr, cy, target):
    lo, hi = np.log(1e-4), np.log(100.0)           # fm_eff falls as KBILE rises
    f_lo, f_hi = fm_eff_of(tr, cy, np.exp(lo))[0], fm_eff_of(tr, cy, np.exp(hi))[0]
    if not (f_hi < target < f_lo):
        return None
    for _ in range(22):
        mid = 0.5 * (lo + hi)
        f = fm_eff_of(tr, cy, np.exp(mid))[0]
        lo, hi = (mid, hi) if f > target else (lo, mid)
    return float(np.exp(0.5 * (lo + hi)))


def job(args):
    pair, tr, cy = args
    kb = solve_kbile(tr, cy, pair["fm_eff"])
    rows = []
    if kb is None:
        return [dict(victim=pair["victim"], fm_eff=pair["fm_eff"], perpetrator=pair["perpetrator"], transporter=tr, cyp=cy,
                     KBILE=np.nan, I_over_Ki=np.nan, auc_ratio=np.nan, note="target fm_eff not reachable")]
    base_fm, base = fm_eff_of(tr, cy, kb)
    key = "ri_up" if pair["perpetrator"] == "rifampicin" else "ri_cyp"
    for lv in LEVELS:
        r = plasma(tr, cy, kb, **{key: lv})
        rows.append(dict(victim=pair["victim"], fm_eff=pair["fm_eff"], perpetrator=pair["perpetrator"], transporter=tr, cyp=cy,
                         KBILE=kb, I_over_Ki=lv, auc_ratio=r["AUC_p"] / base["AUC_p"], note=f"baseline fm_eff={base_fm:.3f}"))
    return rows


def main():
    os.makedirs("results", exist_ok=True)
    tasks = [(p, tr, cy) for p in DRUG_PAIRS for tr, cy in CONFIGS]
    with Pool(max(1, (os.cpu_count() or 2) - 1)) as pool:
        res = pool.map(job, tasks)
    rows = [r for chunk in res for r in chunk]
    with open("results/drug_pairs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    L = ["Drug-pair consistency check (no fitting; illustrative model parameters; fm_eff from the literature where found)", ""]
    for p in DRUG_PAIRS:
        sub = [r for r in rows if r["victim"] == p["victim"] and r["perpetrator"] == p["perpetrator"] and not np.isnan(r["auc_ratio"])]
        L.append(f"{p['victim']} (fm_eff {p['fm_eff']}) + {p['perpetrator']}")
        L.append(f"    fm_eff source: {p['fm_source']}")
        L.append(f"    observed: {p['obs']:g}x  [{p['obs_text']}]")
        L.append(f"    configurations solved: {len(set((r['transporter'], r['cyp']) for r in sub))}/9")
        for lv in LEVELS:
            v = np.array([r["auc_ratio"] for r in sub if r["I_over_Ki"] == lv])
            if len(v):
                L.append(f"    [I]/Ki = {lv:>4}: model AUC ratio median {np.median(v):6.2f}  (range over zonation configs {v.min():.2f}-{v.max():.2f})")
        med = [(lv, float(np.median([r["auc_ratio"] for r in sub if r["I_over_Ki"] == lv]))) for lv in LEVELS]
        ceiling = np.array([r["auc_ratio"] for r in sub if r["I_over_Ki"] == LEVELS[-1]])
        if p["perpetrator"] == "rifampicin":
            # the model has no passive uptake and no extrahepatic clearance, so complete uptake block gives an unbounded AUC;
            # report the [I]/Ki at which the median model ratio equals the observed one (log-log interpolation)
            lx, ly = np.log([m[0] for m in med]), np.log([m[1] for m in med])
            ix = float(np.exp(np.interp(np.log(p["obs"]), ly, lx)))
            L.append(f"    no ceiling (no passive uptake or extrahepatic clearance in the model). Median model ratio equals the observed "
                     f"{p['obs']:g}x at [I]/Ki of about {ix:.0f}.")
        else:
            L.append(f"    near-complete-inhibition ceiling: median {np.median(ceiling):.2f}x (range {ceiling.min():.2f}-{ceiling.max():.2f}); "
                     f"observed {p['obs']:g}x is {p['obs'] / ceiling.max():.1f}x above the highest configuration: the model UNDER-predicts this interaction.")
        L.append("")
    L.append("Notes")
    L.append("  * The CYP-inhibitor ceiling is below 1/(1-fm_eff) (3.1 for fm_eff 0.68; 10 for 0.9). Checked: this is not saturation (at low dose the")
    L.append("    ceiling is still 1.4-1.8x). Likely cause (inferred, not tested): blocking metabolism raises hepatocyte drug, which increases biliary")
    L.append("    loss and efflux back to blood, so total clearance falls less than the classic well-stirred bound predicts.")
    L.append("  * Rifampicin and simvastatin acid are not paired: the clinical effect there is induction after repeated dosing (not modelled).")
    L.append("  * Observed ratios were read from abstracts or database records, not from the full papers.")
    txt = "\n".join(L)
    open("results/drug_pairs_summary.txt", "w", encoding="utf-8").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()

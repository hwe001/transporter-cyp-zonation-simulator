"""
Revision analysis 1: do the intrahepatic signatures show up in plasma?

Reviewer 1 asked how the intrahepatic predictions translate to clinically
measurable endpoints (plasma AUC, Cmax). This script runs the extended model
with a recirculating plasma pool (bolus parent dose, metabolite cleared from
plasma by a first-order extrahepatic rate) and reports, for all nine
transporter x CYP zonation combinations and for a transporter inhibitor and a
CYP inhibitor:

  * plasma AUC of parent and metabolite, plasma metabolite Cmax,
  * time-integrated (AUC-based) intrahepatic CV:PV of parent and metabolite,
  * each as a ratio to the no-inhibitor baseline.

Inhibitor strength is given as [I]/Ki, so no particular perpetrator's Ki is
assumed. Parent biliary secretion (KBILE, flat) is on so that the metabolized
fraction of total elimination is below 1.

Usage:  python analysis_systemic.py        (writes results/systemic_endpoints.csv)
"""
import csv
import os
import numpy as np
import extended_model as E

ZON = ["pericentral", "flat", "periportal"]
T_END = 600.0
OVER = dict(KBILE=0.2)
# Perpetrators: rifampicin (acute OATP/Oatp uptake inhibitor) and ketoconazole (CYP3A inhibitor).
# Strength is [I]/Ki. 13.3 and 16.0 equal the ratios used in the submitted DDI figure (4/0.3 and 8/0.5);
# the sweep covers weak to strong inhibition so no single Ki is assumed.
PERPETRATORS = {"rifampicin": "ri_up", "ketoconazole": "ri_cyp"}
SWEEP = [1.0, 3.0, 10.0, 13.3, 16.0, 30.0]


def run(tr, cy, fm=0.5, **kw):
    t_end = T_END
    while True:   # lengthen the window until plasma parent is essentially cleared, so AUC(0-t) ~ AUC(0-inf)
        r = E.simulate(tr, cy, plasma=True, t_end=t_end, n_out=1500, fm=fm, **OVER, **kw)
        if r["Cp_end_frac"] < 1e-3:
            break
        t_end *= 2
        assert t_end <= 20000, "plasma parent not cleared"
    return dict(
        AUC_p=r["AUC_p"], AUC_mp=r["AUC_mp"], Cmax_mp=r["Cmax_mp"],
        AUCh_parent=r["AUC_Ch"].mean(), AUCh_metab=r["AUC_Cm"].mean(),
        cvpv_AUC_parent=E.cv_pv(r["AUC_Ch"]), cvpv_AUC_metab=E.cv_pv(r["AUC_Cm"]),
    )


def main(fm=0.5, out="results/systemic_endpoints.csv"):
    os.makedirs(os.path.dirname(out), exist_ok=True)
    rows = []
    for tr in ZON:
        for cy in ZON:
            base = run(tr, cy, fm=fm)
            for name, key in PERPETRATORS.items():
                for ratio in SWEEP:
                    inh = run(tr, cy, fm=fm, **{key: ratio})
                    rows.append(dict(
                        transporter=tr, cyp=cy, fm=fm, perpetrator=name, I_over_Ki=ratio,
                        plasma_AUC_parent_ratio=inh["AUC_p"] / base["AUC_p"],
                        plasma_AUC_metab_ratio=inh["AUC_mp"] / base["AUC_mp"],
                        plasma_Cmax_metab_ratio=inh["Cmax_mp"] / base["Cmax_mp"],
                        hepatic_AUC_parent_ratio=inh["AUCh_parent"] / base["AUCh_parent"],
                        hepatic_AUC_metab_ratio=inh["AUCh_metab"] / base["AUCh_metab"],
                        cvpv_parent_base=base["cvpv_AUC_parent"], cvpv_parent_inh=inh["cvpv_AUC_parent"],
                        cvpv_metab_base=base["cvpv_AUC_metab"], cvpv_metab_inh=inh["cvpv_AUC_metab"],
                    ))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return rows


if __name__ == "__main__":
    rows = main()
    print("Representative victim (non-zonated transporter, pericentral CYP, fm=0.5)")
    print(f"{'perpetrator':>13} {'[I]/Ki':>6} {'AUC parent':>10} {'AUC metab':>10} {'Cmax metab':>10}   parent CV:PV (AUC)")
    for r in rows:
        if r["transporter"] == "flat" and r["cyp"] == "pericentral":
            print(f"{r['perpetrator']:>13} {r['I_over_Ki']:6.1f} {r['plasma_AUC_parent_ratio']:10.2f} "
                  f"{r['plasma_AUC_metab_ratio']:10.2f} {r['plasma_Cmax_metab_ratio']:10.2f}   "
                  f"{r['cvpv_parent_base']:.2f} -> {r['cvpv_parent_inh']:.2f}")
    # Is the perpetrator identifiable from plasma alone? Rule: rifampicin-type (uptake) inhibition leaves
    # metabolite AUC ~unchanged (>0.7x) while ketoconazole-type (CYP) inhibition cuts it (<0.7x).
    for lvl in (10.0, 30.0):
        t = [r for r in rows if r["perpetrator"] == "rifampicin" and r["I_over_Ki"] == lvl]
        c = [r for r in rows if r["perpetrator"] == "ketoconazole" and r["I_over_Ki"] == lvl]
        ok = sum(a["plasma_AUC_metab_ratio"] > 0.7 > b["plasma_AUC_metab_ratio"] for a, b in zip(t, c))
        print(f"At [I]/Ki = {lvl:g}: metabolite-AUC rule separates the two perpetrators in {ok}/9 zonation configurations.")

"""
Revision analysis 2: global parameter-uncertainty analysis.

Reviewer 1 asked how uncertainty in the illustrative parameters affects the
predictions. All parameters are drawn jointly by Latin hypercube sampling from
wide ranges (log-uniform, about one order of magnitude around the baseline;
fm uniform 0.1-0.9). For every draw the script checks the paper's claims:

  C1  parent CV:PV ranks pericentral > flat > periportal transporter, for each CYP shape
  C2  metabolite CV:PV ranks pericentral > flat > periportal CYP, for each transporter shape
  C3  non-zonated transporter + pericentral CYP gives opposing gradients
      (parent CV:PV < 1 and metabolite CV:PV > 1)
  C4  spatial signature of the perpetrators: ketoconazole (CYP3A) changes the
      parent CV:PV by a larger factor than rifampicin (uptake) does
  C5  plasma signature: ketoconazole lowers metabolite AUC by more than rifampicin does
      (rifampicin ratio > ketoconazole ratio)

and records how long the spatial profile takes to reach steady state (answering
the minor comment on the 10-20 min plateau). Rank-based partial correlation
coefficients (PRCC) show which parameters drive each output.

Usage:  python analysis_uncertainty.py [n_samples] [seed]
Writes: results/uncertainty_samples.csv, results/uncertainty_summary.txt
"""
import csv
import os
import sys
from multiprocessing import Pool

import numpy as np
from scipy.stats import qmc, rankdata

import extended_model as E

ZON = ["pericentral", "flat", "periportal"]
T_SS = 300.0      # steady-state window for the spatial grid (min)
T_PLASMA0 = 600.0

# name: (low, high, scale)
RANGES = {
    "VMAX0": (3.0, 30.0, "log"), "KM": (2.5, 25.0, "log"), "F": (2.0, 30.0, "log"),
    "KEF": (0.1, 8.0, "log"), "KM_CYP": (1.0, 50.0, "log"), "KEFM": (0.1, 8.0, "log"),
    "fm": (0.1, 0.9, "lin"), "dose": (1.0, 30.0, "log"),
    "KBILE": (0.02, 2.0, "log"), "KEL_M": (0.01, 0.5, "log"), "VP": (10.0, 60.0, "log"),
    "ri_up": (3.0, 30.0, "log"), "ri_cyp": (3.0, 30.0, "log"),
}
NAMES = list(RANGES)


def draw(n, seed):
    u = qmc.LatinHypercube(d=len(NAMES), seed=seed).random(n)
    out = np.empty_like(u)
    for j, k in enumerate(NAMES):
        lo, hi, sc = RANGES[k]
        out[:, j] = np.exp(np.log(lo) + u[:, j] * (np.log(hi) - np.log(lo))) if sc == "log" else lo + u[:, j] * (hi - lo)
    return out


def t_to_steady(t, series_cvpv, tol=0.02):
    """First time after which the CV:PV stays within tol (relative) of its final value."""
    final = series_cvpv[-1]
    ok = np.abs(series_cvpv / final - 1) <= tol
    bad = np.where(~ok)[0]
    return t[0] if len(bad) == 0 else (t[bad[-1] + 1] if bad[-1] + 1 < len(t) else np.nan)


def ranked(vals):          # strictly pericentral > flat > periportal
    return vals[0] > vals[1] > vals[2]


def one(args):
    i, row = args
    p = dict(zip(NAMES, row))
    par = {k: p[k] for k in ("VMAX0", "KM", "F", "KEF", "KM_CYP", "KEFM", "fm", "dose")}
    res = {"i": i, **p}
    try:
        # --- spatial grid at steady state (no plasma loop) ---
        grid = {(tr, cy): E.simulate(tr, cy, t_end=T_SS, n_out=1200 if (tr, cy) == ("flat", "pericentral") else 40, **par)
                for tr in ZON for cy in ZON}
        ch = {k: E.cv_pv(v["Ch"]) for k, v in grid.items()}
        cm = {k: E.cv_pv(v["Cm"]) for k, v in grid.items()}
        res["C1"] = int(all(ranked([ch[(tr, cy)] for tr in ZON]) for cy in ZON))
        res["C2"] = int(all(ranked([cm[(tr, cy)] for cy in ZON]) for tr in ZON))
        rep = ("flat", "pericentral")
        res["ch_cvpv_rep"], res["cm_cvpv_rep"] = ch[rep], cm[rep]
        res["C3"] = int(ch[rep] < 1 < cm[rep])
        g = grid[rep]
        res["t_ss_parent"] = t_to_steady(g["t"], np.array([E.cv_pv(g["Ch_t"][:, k]) for k in range(len(g["t"]))]))
        res["t_ss_metab"] = t_to_steady(g["t"], np.array([E.cv_pv(g["Cm_t"][:, k]) + 0 for k in range(len(g["t"]))]))
        # --- perpetrators at steady state: spatial signature ---
        rif = E.simulate(*rep, ri_up=p["ri_up"], t_end=T_SS, n_out=50, **par)
        ket = E.simulate(*rep, ri_cyp=p["ri_cyp"], t_end=T_SS, n_out=50, **par)
        d_rif = abs(np.log(E.cv_pv(rif["Ch"]) / ch[rep]))
        d_ket = abs(np.log(E.cv_pv(ket["Ch"]) / ch[rep]))
        res["dlog_cvpv_rif"], res["dlog_cvpv_ket"] = d_rif, d_ket
        res["C4"] = int(d_ket > d_rif)
        # --- plasma endpoints ---
        pl = {k: par[k] for k in par}
        pl.update(KBILE=p["KBILE"], KEL_M=p["KEL_M"], VP=p["VP"])

        def plasma(**inh):
            t_end = T_PLASMA0
            while True:
                r = E.simulate(*rep, plasma=True, t_end=t_end, n_out=600, **pl, **inh)
                if r["Cp_end_frac"] < 1e-3 or t_end > 20000:
                    return r
                t_end *= 2
        b, r1, r2 = plasma(), plasma(ri_up=p["ri_up"]), plasma(ri_cyp=p["ri_cyp"])
        res["auc_p_rif"], res["auc_p_ket"] = r1["AUC_p"] / b["AUC_p"], r2["AUC_p"] / b["AUC_p"]
        res["auc_m_rif"], res["auc_m_ket"] = r1["AUC_mp"] / b["AUC_mp"], r2["AUC_mp"] / b["AUC_mp"]
        res["C5"] = int(res["auc_m_rif"] > res["auc_m_ket"])
        res["ok"] = 1
    except Exception as e:          # record solver failures instead of silently dropping them
        res["ok"] = 0
        res["err"] = str(e)[:80]
    return res


def prcc(X, y):
    """Partial rank correlation of each column of X with y."""
    R = np.column_stack([rankdata(X[:, j]) for j in range(X.shape[1])])
    ry = rankdata(y)
    out = []
    for j in range(R.shape[1]):
        others = np.delete(R, j, axis=1)
        A = np.column_stack([np.ones(len(ry)), others])
        res_x = R[:, j] - A @ np.linalg.lstsq(A, R[:, j], rcond=None)[0]
        res_y = ry - A @ np.linalg.lstsq(A, ry, rcond=None)[0]
        out.append(np.corrcoef(res_x, res_y)[0, 1])
    return np.array(out)


def main(n=400, seed=1):
    os.makedirs("results", exist_ok=True)
    X = draw(n, seed)
    with Pool(max(1, (os.cpu_count() or 2) - 1)) as pool:
        rows = pool.map(one, list(enumerate(X)), chunksize=2)
    keys = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("i", *NAMES), k))
    with open("results/uncertainty_samples.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)

    good = [r for r in rows if r.get("ok")]
    L = [f"Global uncertainty analysis: {len(rows)} Latin-hypercube draws (seed {seed}), {len(good)} solved, {len(rows) - len(good)} solver failures.",
         "Ranges (log-uniform unless noted): " + "; ".join(f"{k} {RANGES[k][0]:g}-{RANGES[k][1]:g}" for k in NAMES), ""]
    for c, text in [("C1", "parent CV:PV ordered by transporter zonation (all 3 CYP shapes)"),
                    ("C2", "metabolite CV:PV ordered by CYP zonation (all 3 transporter shapes)"),
                    ("C3", "flat transporter + pericentral CYP: parent CV:PV<1 and metabolite CV:PV>1"),
                    ("C4", "ketoconazole shifts parent CV:PV more than rifampicin"),
                    ("C5", "ketoconazole lowers plasma metabolite AUC more than rifampicin")]:
        v = np.array([r[c] for r in good])
        k, m = int(v.sum()), len(v)
        lo, hi = _wilson(k, m)
        L.append(f"{c}: holds in {k}/{m} draws ({100 * k / m:.1f}%, 95% CI {100 * lo:.1f}-{100 * hi:.1f}%)  [{text}]")
    for key, label in [("t_ss_parent", "parent"), ("t_ss_metab", "metabolite")]:
        v = np.array([r[key] for r in good], float)
        v = v[~np.isnan(v)]
        L.append(f"Time for {label} CV:PV to settle within 2% of its final value (flat/pericentral): median {np.median(v):.1f} min, "
                 f"5-95th percentile {np.percentile(v, 5):.1f}-{np.percentile(v, 95):.1f} min, max {v.max():.0f} min")
    L.append("")
    Xg = np.array([[r[k] for k in NAMES] for r in good])
    L.append("PRCC (rank partial correlation) of inputs with outputs; |PRCC|>0.3 marked *")
    L.append(f"{'input':>8} " + " ".join(f"{o:>14}" for o in ["log ch_cvpv", "log cm_cvpv", "log auc_p_rif", "log auc_m_rif", "log auc_m_ket"]))
    outs = [np.log([r["ch_cvpv_rep"] for r in good]), np.log([r["cm_cvpv_rep"] for r in good]),
            np.log([r["auc_p_rif"] for r in good]), np.log([r["auc_m_rif"] for r in good]), np.log([r["auc_m_ket"] for r in good])]
    P = np.array([prcc(Xg, o) for o in outs])
    for j, k in enumerate(NAMES):
        L.append(f"{k:>8} " + " ".join(f"{P[a, j]:>+13.2f}{'*' if abs(P[a, j]) > 0.3 else ' '}" for a in range(len(outs))))
    txt = "\n".join(L)
    open("results/uncertainty_summary.txt", "w", encoding="utf-8").write(txt + "\n")
    print(txt)


def _wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    main(n, seed)

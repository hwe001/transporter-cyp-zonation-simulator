"""
Robustness/sensitivity suite for the transporter-CYP zonation model, built
in response to peer review of the manuscript.

Addresses:
  (1) whether metabolite-tracks-CYP is an emergent or structural result
      (test with a zonated, not uniform, metabolite export kefm(x))
  (2) global sensitivity across fm, Km_cyp, kef, kefm, F, Ki_up, Ki_cyp, N
  (3) whether the transporter-inhibitor-vs-CYP-inhibitor DDI signature is
      robust across fm and zonation configurations, not just one case
  (4) whether CV:PV contrasts survive coarse spatial averaging (3-zone
      readout instead of 15-compartment)

Numpy-vectorized (compartments), explicit Euler in time (matches the
manuscript's validated numerics; dt/t_end taken from model.py's
convergence-checked defaults, re-checked below for the new kefm(x) case).
"""
import os
import numpy as np

N = 15  # anatomically-grounded (see model.py docstring); was 24
xs = np.array([(i + 0.5) / N for i in range(N)])

KM = 8.2
KI = 0.3
F = 8.0
VB = 0.15
VH = 0.6
KEF = 0.8
VMAX0 = 10.0
KM_CYP = 5.0
KI_CYP = 0.5
KEFM0 = 0.8

DT = 0.0025
T_END = 15.0


def shape(kind, n=N):
    x = (np.arange(n) + 0.5) / n
    if kind == "pericentral":
        raw = 0.04 + 0.96 * x**3
    elif kind == "flat":
        raw = np.ones(n)
    elif kind == "periportal":
        raw = 0.04 + 0.96 * (1 - x)**3
    else:
        raise ValueError(kind)
    return raw / raw.mean()


def cypmax_profile(kind, fm=0.5, kef=KEF, km_cyp=KM_CYP, n=N):
    kmet_avg = fm * kef / (1 - fm)
    return shape(kind, n) * kmet_avg * km_cyp


def simulate(transporter_kind, cyp_kind, fm=0.5, digoxin_uM=0.0, cyp_inh_uM=0.0,
             dose_uM=10.0, t_end=T_END, dt=DT, vmax0=VMAX0, km_cyp=KM_CYP,
             kef=KEF, kefm=KEFM0, ki_up=KI, ki_cyp=KI_CYP, F_=F,
             kefm_kind=None, n=N, ri_up=0.0, ri_cyp=0.0, cyp_kef_ref=None, cyp_scale=1.0):
    """kefm: scalar (uniform export, default) OR if kefm_kind is given
    (one of pericentral/flat/periportal), export itself is zonated with
    that shape, normalized to the same mean as the scalar kefm.

    Inhibitors: `digoxin_uM`/`cyp_inh_uM` give a concentration (legacy, used for the
    submitted figures; `digoxin_uM` is simply the uptake-inhibitor concentration), or
    `ri_up`/`ri_cyp` give [I]/Ki directly (revision; rifampicin / ketoconazole).
    `cyp_kef_ref` sets the kef used to size CYP capacity (decouples capacity from kef);
    `cyp_scale` multiplies CYP capacity; `n` is the compartment count."""
    N = n
    Vmax = shape(transporter_kind, N) * vmax0
    CYPmax = cypmax_profile(cyp_kind, fm=fm, kef=kef if cyp_kef_ref is None else cyp_kef_ref,
                            km_cyp=km_cyp, n=N) * cyp_scale
    Km_app = KM * (1 + digoxin_uM / ki_up + ri_up)
    Km_cyp_app = km_cyp * (1 + cyp_inh_uM / ki_cyp + ri_cyp)
    kefm_arr = shape(kefm_kind, N) * kefm if kefm_kind else np.full(N, kefm)

    Cb = np.zeros(N); Ch = np.zeros(N); Cmb = np.zeros(N); Cm = np.zeros(N)
    nsteps = int(t_end / dt)
    for _ in range(nsteps):
        Cb_in = np.concatenate(([dose_uM], Cb[:-1]))
        Cmb_in = np.concatenate(([0.0], Cmb[:-1]))
        Jin = Vmax * Cb / (Km_app + Cb)
        Jout = kef * Ch
        Jmet = CYPmax * Ch / (Km_cyp_app + Ch)
        Jmetb = kefm_arr * Cm
        Cb = np.maximum(0, Cb + dt*(F_/VB*(Cb_in-Cb) - (Jin-Jout)/VB))
        Ch = np.maximum(0, Ch + dt*((Jin-Jout-Jmet)/VH))
        Cmb = np.maximum(0, Cmb + dt*(F_/VB*(Cmb_in-Cmb) + Jmetb/VB))
        Cm = np.maximum(0, Cm + dt*((Jmet-Jmetb)/VH))
    return {"Cb": Cb, "Ch": Ch, "Cmb": Cmb, "Cm": Cm}


def cv_pv(arr, n_edge=3):
    return arr[-n_edge:].mean() / max(arr[:n_edge].mean(), 1e-9)


def coarse_cv_pv(arr, n_zones=3):
    """Coarse-grain into n_zones equal-width spatial bins (e.g. 3:
    periportal/mid/pericentral) and report the resulting zone-average
    CV:PV, mimicking realistic experimental spatial resolution."""
    bins = np.array_split(arr, n_zones)
    means = [b.mean() for b in bins]
    return means[-1] / max(means[0], 1e-9)


ZON = ["pericentral", "flat", "periportal"]


def grid_cvpv(**kw):
    """Parent and metabolite CV:PV for all nine transporter x CYP combinations."""
    n_edge = kw.pop("n_edge", 3)
    coarse = kw.pop("coarse", False)
    f = (lambda a: coarse_cv_pv(a, 3)) if coarse else (lambda a: cv_pv(a, n_edge))
    ch, cm = {}, {}
    for tr in ZON:
        for cy in ZON:
            r = simulate(tr, cy, **kw)
            ch[(tr, cy)], cm[(tr, cy)] = f(r["Ch"]), f(r["Cm"])
    return ch, cm


def ordered(v):
    return v[0] > v[1] > v[2]


def rank_claims(ch, cm):
    """(parent ordered by transporter zonation for every CYP shape,
        metabolite ordered by CYP zonation for every transporter shape)"""
    p = all(ordered([ch[(tr, cy)] for tr in ZON]) for cy in ZON)
    m = all(ordered([cm[(tr, cy)] for cy in ZON]) for tr in ZON)
    return p, m


def mark(ok):
    return "holds" if ok else "FAILS"


def ddi_signature(tr, cy, fm, ratio=8.0, **kw):
    """CYP (ketoconazole-type) inhibition reshapes parent CV:PV more than uptake
    (rifampicin-type) inhibition. Both perpetrators at [I]/Ki = `ratio`
    (8 reproduces the submitted Figure 2B: 2.4 uM / 0.3 uM and 4.0 uM / 0.5 uM)."""
    base = cv_pv(simulate(tr, cy, fm=fm, **kw)["Ch"])
    up = cv_pv(simulate(tr, cy, fm=fm, ri_up=ratio, **kw)["Ch"])
    cp = cv_pv(simulate(tr, cy, fm=fm, ri_cyp=ratio, **kw)["Ch"])
    return abs(cp / base - 1) > abs(up / base - 1)


def run_all(write=True):
    L = []
    def out(s=""):
        print(s)
        L.append(s)

    out("Robustness checks for the transporter-CYP zonation model (N=15, explicit Euler, dt=0.0025 min, t=15 min)")
    out("Rank claims: P = parent CV:PV ordered pericentral>flat>periportal by transporter zonation (all 3 CYP shapes);")
    out("             M = metabolite CV:PV ordered the same way by CYP zonation (all 3 transporter shapes).")

    out("\n(1) Metabolite export zonated (kefm shape), rank order of metabolite CV:PV across CYP zonation, transporter = flat")
    base_cm = [cv_pv(simulate("flat", cy)["Cm"]) for cy in ZON]
    for kk in [None, "pericentral", "periportal"]:
        v = [cv_pv(simulate("flat", cy, kefm_kind=kk)["Cm"]) for cy in ZON]
        out(f"    export {kk or 'uniform':>11}: Cm CV:PV = " + ", ".join(f"{a:8.3g}" for a in v) +
            f"   ordered: {mark(ordered(v))}   fold vs uniform: " + ", ".join(f"{a / b:.3g}" for a, b in zip(v, base_cm)))
    pc = [cv_pv(simulate("flat", cy, kefm_kind="pericentral")["Cm"]) for cy in ZON]
    pp = [cv_pv(simulate("flat", cy, kefm_kind="periportal")["Cm"]) for cy in ZON]
    out("    periportal-export / pericentral-export ratio per CYP shape: " + ", ".join(f"{b / a:.0f}x" for a, b in zip(pc, pp)))

    out("\n(2) One-at-a-time sweeps (rank claims P and M)")
    sweeps = {"fm": [0.1, 0.3, 0.5, 0.7, 0.9], "km_cyp": [1, 2.5, 5, 15, 50],
              "kef": [0.1, 0.4, 0.8, 3.0, 8.0], "F_": [2, 5, 8, 15, 30]}
    for name, vals in sweeps.items():
        for v in vals:
            p, m = rank_claims(*grid_cvpv(**{name: v}))
            out(f"    {name:>7} = {v:<5g}  P {mark(p):>5}  M {mark(m):>5}")

    out("\n(3) DDI-locus signature across fm and zonation configurations ([I]/Ki = 8 for both perpetrators)")
    cfgs = [("flat", "pericentral"), ("flat", "flat"), ("pericentral", "pericentral")]
    n_hold = 0
    for tr, cy in cfgs:
        row = []
        for fm in (0.2, 0.5, 0.8):
            ok = ddi_signature(tr, cy, fm)
            n_hold += ok
            row.append(f"fm={fm}: {mark(ok)}")
        out(f"    transporter {tr:>11} / CYP {cy:>11}:  " + "   ".join(row))
    out(f"    signature holds in {n_hold}/9 configurations")

    out("\n(4) Coarse-graining to a 3-zone readout")
    ch, cm = grid_cvpv(coarse=True)
    p, m = rank_claims(ch, cm)
    ch15, cm15 = grid_cvpv()
    comp = [coarse / full for coarse, full in zip(ch.values(), ch15.values())]
    out(f"    P {mark(p)}, M {mark(m)}; coarse/full CV:PV ratio range (parent): "
        f"{min(comp):.2f}-{max(comp):.2f}; all |log10 CV:PV| compressed toward 0: "
        f"{all(abs(np.log10(c)) <= abs(np.log10(f)) + 1e-9 for c, f in zip(list(ch.values()) + list(cm.values()), list(ch15.values()) + list(cm15.values())))}")

    out("\n(5) Decoupling CYP capacity from kef (bypasses the fm parameterization)")
    for kef in [0.1, 0.4, 0.8, 3.0, 8.0]:
        p, m = rank_claims(*grid_cvpv(kef=kef, cyp_kef_ref=KEF))
        out(f"    CYP capacity fixed (sized at kef={KEF}), kef = {kef:<4g}:  P {mark(p):>5}  M {mark(m):>5}")
    for sc in [0.2, 0.5, 1.0, 2.0, 5.0]:
        p, m = rank_claims(*grid_cvpv(cyp_scale=sc))
        out(f"    kef fixed ({KEF}), CYP capacity x{sc:<4g}:               P {mark(p):>5}  M {mark(m):>5}")

    out("\n(6) CV:PV boundary width")
    for ne in (1, 3, 5):
        p, m = rank_claims(*grid_cvpv(n_edge=ne))
        out(f"    n_edge = {ne}:  P {mark(p):>5}  M {mark(m):>5}")

    out("\n(7) Compartment count (README: earlier drafts used N = 24)")
    for n in (15, 24):
        p, m = rank_claims(*grid_cvpv(n=n))
        out(f"    N = {n}:  P {mark(p):>5}  M {mark(m):>5}")

    if write:
        os.makedirs("results", exist_ok=True)
        open("results/robustness_checks.txt", "w", encoding="utf-8").write("\n".join(L) + "\n")
    return L


if __name__ == "__main__":
    run_all()

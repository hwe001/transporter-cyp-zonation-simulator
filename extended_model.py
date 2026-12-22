"""
Extended lobule model used in the revision (responds to reviewer comments on
systemic endpoints, additional elimination pathways and parameter uncertainty).

It is the same 15-compartment model as model.py / sensitivity_suite.py, with
three optional additions, all switched off by default so that the default
call reproduces the submitted numbers:

  1. Systemic loop (`plasma=True`): the lobule outflow returns to a well-mixed
     plasma pool (parent and metabolite) that also feeds the lobule inflow, so
     plasma AUC and Cmax of parent and metabolite can be read out next to the
     intrahepatic readouts. The metabolite is cleared from plasma by a
     first-order extrahepatic rate (kel_m).
  2. Biliary secretion of parent (`kbile`, with its own zonation shape) and of
     metabolite (`kbile_m`), as irreversible losses from the hepatocyte pool.
  3. Inhibitors specified as the ratio [I]/Ki (`ri_up`, `ri_cyp`), so results do
     not depend on a particular perpetrator's Ki.

Time integration uses scipy's LSODA (stiffness-adaptive), not explicit Euler,
so large rate constants cannot cause numerical instability. Units are the
paper's arbitrary units (a.u.); concentrations are in uM.
"""
import numpy as np
from scipy.integrate import solve_ivp

N = 15
xs = (np.arange(N) + 0.5) / N

BASE = dict(
    KM=8.2, F=8.0, VB=0.15, VH=0.6, KEF=0.8, VMAX0=10.0, KM_CYP=5.0, KEFM=0.8,
    fm=0.5, dose=10.0,
    VP=20.0,      # plasma pool volume, a.u. (illustrative, ~9x total sinusoidal blood volume)
    KEL_M=0.05,   # /min, extrahepatic metabolite clearance from plasma (illustrative)
    KBILE=0.0, KBILE_M=0.0,   # /min, biliary secretion (default off; analyses that use the plasma loop set KBILE>0)
)


def shape(kind):
    if kind == "pericentral":
        raw = 0.04 + 0.96 * xs ** 3
    elif kind == "flat":
        raw = np.ones(N)
    elif kind == "periportal":
        raw = 0.04 + 0.96 * (1 - xs) ** 3
    else:
        raise ValueError(kind)
    return raw / raw.mean()


def cv_pv(arr, n_edge=3):
    return arr[-n_edge:].mean() / max(arr[:n_edge].mean(), 1e-12)


def simulate(tr="flat", cy="pericentral", ri_up=0.0, ri_cyp=0.0, plasma=False,
             t_end=15.0, kefm_kind=None, bile_kind="flat", bile_m_kind="flat",
             n_out=400, rtol=1e-8, atol=1e-10, **over):
    """Integrate the model. Returns a dict of final profiles and, in plasma
    mode, plasma time courses with AUC (0..t_end) and Cmax."""
    p = {**BASE, **over}
    N_ = N
    Vmax = shape(tr) * p["VMAX0"]
    kmet_avg = p["fm"] * p["KEF"] / (1 - p["fm"])
    CYPmax = shape(cy) * kmet_avg * p["KM_CYP"]
    km_app = p["KM"] * (1 + ri_up)
    kmc_app = p["KM_CYP"] * (1 + ri_cyp)
    kefm = shape(kefm_kind) * p["KEFM"] if kefm_kind else np.full(N_, p["KEFM"])
    kb = shape(bile_kind) * p["KBILE"]
    kbm = shape(bile_m_kind) * p["KBILE_M"]
    F, VB, VH, KEF = p["F"], p["VB"], p["VH"], p["KEF"]

    # state: Cb, Ch, Cmb, Cm (N each), then Cp, Cmp, AUCp, AUCmp, AUCh (hepatocyte mean parent)
    def rhs(t, y):
        Cb, Ch, Cmb, Cm = y[:N_], y[N_:2 * N_], y[2 * N_:3 * N_], y[3 * N_:4 * N_]
        Cp, Cmp = y[4 * N_], y[4 * N_ + 1]
        cin = Cp if plasma else p["dose"]
        mcin = Cmp if plasma else 0.0
        Cb_in = np.concatenate(([cin], Cb[:-1]))
        Cmb_in = np.concatenate(([mcin], Cmb[:-1]))
        Jin = Vmax * Cb / (km_app + Cb)
        Jout = KEF * Ch
        Jmet = CYPmax * Ch / (kmc_app + Ch)
        Jmetb = kefm * Cm
        d = np.empty_like(y)
        d[:N_] = F / VB * (Cb_in - Cb) - (Jin - Jout) / VB
        d[N_:2 * N_] = (Jin - Jout - Jmet - kb * Ch) / VH
        d[2 * N_:3 * N_] = F / VB * (Cmb_in - Cmb) + Jmetb / VB
        d[3 * N_:4 * N_] = (Jmet - Jmetb - kbm * Cm) / VH
        if plasma:
            d[4 * N_] = F / p["VP"] * (Cb[-1] - Cp)
            d[4 * N_ + 1] = F / p["VP"] * (Cmb[-1] - Cmp) - p["KEL_M"] * Cmp
            d[4 * N_ + 2] = Cp
            d[4 * N_ + 3] = Cmp
        else:
            d[4 * N_:] = 0.0
        d[4 * N_ + 4:5 * N_ + 4] = Ch          # AUC of hepatocyte parent, per compartment
        d[5 * N_ + 4:6 * N_ + 4] = Cm          # AUC of hepatocyte metabolite, per compartment
        return d

    y0 = np.zeros(6 * N_ + 4)
    if plasma:
        y0[4 * N_] = p["dose"]
    t_eval = np.linspace(0, t_end, n_out)
    sol = solve_ivp(rhs, (0, t_end), y0, method="LSODA", t_eval=t_eval, rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(sol.message)
    y = sol.y
    out = dict(
        Cb=y[:N_, -1], Ch=y[N_:2 * N_, -1], Cmb=y[2 * N_:3 * N_, -1], Cm=y[3 * N_:4 * N_, -1],
        t=sol.t, Ch_t=y[N_:2 * N_], Cm_t=y[3 * N_:4 * N_], Ch_mean_t=y[N_:2 * N_].mean(axis=0), Cm_mean_t=y[3 * N_:4 * N_].mean(axis=0),
        AUC_Ch=y[4 * N_ + 4:5 * N_ + 4, -1], AUC_Cm=y[5 * N_ + 4:6 * N_ + 4, -1],
    )
    if plasma:
        Cp, Cmp = y[4 * N_], y[4 * N_ + 1]
        out.update(Cp=Cp, Cmp=Cmp, AUC_p=y[4 * N_ + 2, -1], AUC_mp=y[4 * N_ + 3, -1],
                   Cmax_mp=Cmp.max(), Cp_end_frac=Cp[-1] / p["dose"])
    return out

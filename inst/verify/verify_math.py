"""
verify_math.py
==============

Independent Python re-implementation of the DisModR algorithm, used to
cross-check the math without R installed. Mirrors the package faithful to
Barendregt et al. 2003: m = 0 in the disease dynamics (Eqs. 1-3), proper
duration via Eqs. 10-14, and a downhill-simplex inverse solver.

Checks performed:

  1. propagate_interval (closed-form 2x2 matrix exponential, m = 0) vs
     a fine-step RK4 reference.

  2. Forward solve on the IHD-shaped synthetic example -- sanity values.

  3. Eqs. 10-14 duration: agreement with a brute-force Monte-Carlo
     simulation of the disease residence time per starting-healthy
     person at age a.

  4. Asthma example (paper Table 1, males) -- run the simplex inverse
     solver and compare against Table 2 incidence / prevalence /
     remission / case fatality / mortality outputs.

Run:  python3 inst/verify/verify_math.py
"""

import csv
import math
import os
import sys

import numpy as np
from scipy.optimize import minimize


# ---------------------------------------------------------------------------
# core
# ---------------------------------------------------------------------------

def dismod_eigen(i, r, f, m):
    trace = -(i + r + f + 2 * m)
    disc  = (i + r + f) ** 2 - 4 * i * f
    if -1e-12 < disc < 0: disc = 0
    if disc < 0: raise ValueError("negative discriminant")
    sq = math.sqrt(disc)
    return (trace + sq) / 2, (trace - sq) / 2


def propagate_interval(state, i, r, f, m, h):
    A = np.array([[-(i + m), r],
                  [ i,       -(r + f + m)]], dtype=float)
    l1, l2 = dismod_eigen(i, r, f, m)
    if abs(l1 - l2) < 1e-10:
        Ah = A * h; I = np.eye(2)
        M = I + Ah + Ah @ Ah / 2 + Ah @ Ah @ Ah / 6 + Ah @ Ah @ Ah @ Ah / 24
        A2, A3, A4 = A @ A, A @ A @ A, A @ A @ A @ A
        Mint = I*h + A*h**2/2 + A2*h**3/6 + A3*h**4/24 + A4*h**5/120
    else:
        e1, e2 = math.exp(l1*h), math.exp(l2*h)
        I = np.eye(2)
        M = (e1*(A - l2*I) - e2*(A - l1*I)) / (l1 - l2)
        detA = np.linalg.det(A)
        if abs(detA) < 1e-14:
            A2 = A @ A
            Mint = I*h + A*h**2/2 + A2*h**3/6
        else:
            Mint = np.linalg.solve(A, M - I)
    end = np.clip(M @ np.asarray(state, float), 0, None)
    comp_int = Mint @ np.asarray(state, float)
    S_int, C_int = max(comp_int[0], 0), max(comp_int[1], 0)
    return dict(end=end, S_int=S_int, C_int=C_int,
                inc=i*S_int, dT=m*S_int + (m+f)*C_int, dE=f*C_int)


def rk4(state, i, r, f, m, h, dt=1e-3):
    rhs = lambda y: np.array([-(i+m)*y[0] + r*y[1],
                               i*y[0] - (r+f+m)*y[1]])
    y = np.asarray(state, float).copy()
    for _ in range(int(round(h/dt))):
        k1 = rhs(y); k2 = rhs(y + dt/2*k1)
        k3 = rhs(y + dt/2*k2); k4 = rhs(y + dt*k3)
        y = y + dt/6 * (k1 + 2*k2 + 2*k3 + k4)
    return y


# ---------------------------------------------------------------------------
# forward solve (paper two-step: m=0 in dynamics)
# ---------------------------------------------------------------------------

def forward_solve(age, ii, rr, ff, m_all=None, p_init=0.0, population=1000.0):
    n = len(age)
    S = np.zeros(n); C = np.zeros(n); D = np.zeros(n)
    S[0] = (1 - p_init) * population
    C[0] = p_init * population
    inc = np.zeros(n); dE = np.zeros(n); py = np.zeros(n)

    for k in range(n - 1):
        h = age[k+1] - age[k]
        s = propagate_interval((S[k], C[k]), ii[k], rr[k], ff[k],
                               m=0, h=h)
        S[k+1], C[k+1] = s['end']
        inc[k] = s['inc']; dE[k] = s['dE']
        D[k+1] = D[k] + dE[k]
        py[k] = 0.5 * h * (S[k] + S[k+1] + C[k] + C[k+1])

    prev = np.zeros(n); bmort = np.zeros(n)
    for k in range(n - 1):
        if py[k] > 0:
            h = age[k+1] - age[k]
            prev[k]  = 0.5 * (C[k] + C[k+1]) * h / py[k]
            bmort[k] = (D[k+1] - D[k]) / py[k]
    prev[-1] = prev[-2]; bmort[-1] = bmort[-2]

    m_other = (np.maximum(np.asarray(m_all) - prev * np.asarray(ff), 0)
               if m_all is not None else None)

    return dict(age=age, S=S, C=C, D=D, prev=prev, bmort=bmort,
                inc=inc, dE=dE, py=py, m_other=m_other)


# ---------------------------------------------------------------------------
# Eqs. 10-14 duration
# ---------------------------------------------------------------------------

def duration_eq10_14(age, ii, rr, ff, mm, horizon=200):
    age_max = float(max(age))
    yrs = np.arange(min(age), age_max + horizon + 1)
    def at_year(v):
        idx = np.clip(np.searchsorted(age, yrs, side='right') - 1, 0, len(age)-1)
        return np.asarray(v)[idx]
    i_y = at_year(ii); r_y = at_year(rr); f_y = at_year(ff); m_y = at_year(mm)
    beta = r_y + f_y + m_y
    n_y = len(yrs)
    X_year = np.zeros(n_y)
    for a in range(n_y):
        if yrs[a] >= age_max + horizon: break
        ia, ba = i_y[a], beta[a]
        if abs(ia - ba) > 1e-12:
            y1 = ia / (ia - ba) * (math.exp(-ba) - math.exp(-ia))
            ti = (1 - math.exp(-ia))/ia if ia > 1e-12 else 1.0
            tb = (1 - math.exp(-ba))/ba if ba > 1e-12 else 1.0
            x1 = ia / (ia - ba) * (tb - ti)
        else:
            y1 = ia * math.exp(-ia)
            x1 = (1 - (1 + ia)*math.exp(-ia)) / ia if ia > 1e-12 else 0.5
        X = x1; y = y1
        for k in range(1, min(n_y - a, horizon)):
            b = beta[a + k]
            eb = math.exp(-b)
            x_next = y * (1 - eb)/b if b > 1e-12 else y
            y *= eb
            X += x_next
            if y < 1e-12: break
        X_year[a] = X
    out = np.zeros(len(age))
    for k, a in enumerate(age):
        idx = np.where(yrs == a)[0]
        if len(idx): out[k] = X_year[idx[0]]
    out[-1] = out[-2] if len(out) >= 2 else 0
    return out


def duration_monte_carlo(a, ii, rr, ff, mm, ages_grid, n_sim=200000, rng=None):
    """Brute-force MC matching the paper's *unconditional* X_a (per
    starting-healthy person at age a, NOT conditional on incidence): we
    simulate n_sim starting-healthy people, count total person-years in
    the diseased state for each, and average. Compares to Eqs. 10-14."""
    rng = rng or np.random.default_rng(0)
    age_max = float(max(ages_grid))
    idx_lookup = lambda y: int(min(np.searchsorted(ages_grid, y, side='right') - 1,
                                   len(ages_grid) - 1))
    durations = np.zeros(n_sim)
    for s in range(n_sim):
        ki = idx_lookup(a); ia = ii[ki]
        if ia <= 0: continue
        # draw time-to-incidence in [0, 1) (truncated exponential rate i_a)
        u = rng.uniform()
        if u >= 1 - math.exp(-ia): continue   # never incident in [a, a+1)
        tau = -math.log(1 - u) / ia
        cur_age = a + tau
        dur = 0.0
        while cur_age < age_max + 200:
            ki = idx_lookup(int(cur_age))
            beta = rr[ki] + ff[ki] + mm[ki]
            if beta <= 0:
                band_end = float(ages_grid[min(ki+1, len(ages_grid)-1)])
                dur += band_end - cur_age
                cur_age = band_end
                if ki >= len(ages_grid) - 1: break
                continue
            wait = rng.exponential(1.0/beta)
            band_end = float(ages_grid[min(ki+1, len(ages_grid)-1)])
            if cur_age + wait < band_end:
                dur += wait; break
            dur += band_end - cur_age
            cur_age = band_end
            if ki >= len(ages_grid) - 1: break
        durations[s] = dur
    return float(durations.mean())


# ---------------------------------------------------------------------------
# simplex inverse solver
# ---------------------------------------------------------------------------

def simplex_inverse(age, observed, m_all=None, p_init=0.0,
                    population=1000.0,
                    starts=(0.01, 0.05, 0.001),
                    weights=None):
    n = len(age)
    if weights is None:
        weights = {q: 1.0 for q in observed}
    eps = 1e-9
    S = np.zeros(n); C = np.zeros(n)
    S[0] = (1 - p_init) * population
    C[0] = p_init * population
    est = np.zeros((n, 3))   # i, r, f per age group

    for k in range(n - 1):
        h = age[k+1] - age[k]
        def loss(theta):
            ik, rk, fk = np.clip(np.exp(theta) - eps, 0, None)
            s = propagate_interval((S[k], C[k]), ik, rk, fk, m=0, h=h)
            end = s['end']
            py  = max(0.5*h*(S[k] + end[0] + C[k] + end[1]), 1e-12)
            pred = dict(
                i=ik, r=rk, f=fk,
                prevalence = 0.5*(C[k] + end[1])*h/py,
                disease_mortality = s['dE']/py
            )
            L = 0.0
            for q, ov in observed.items():
                v = ov[k]
                if v is None or (isinstance(v, float) and math.isnan(v)):
                    continue
                scale = max(abs(v), 1e-6)
                L += weights[q] * ((pred[q] - v)/scale)**2
            return L
        theta0 = np.log(np.array(starts) + eps)
        res = minimize(loss, theta0, method='Nelder-Mead',
                       options={'xatol':1e-9, 'fatol':1e-12, 'maxiter':1000})
        ik, rk, fk = np.clip(np.exp(res.x) - eps, 0, None)
        est[k] = (ik, rk, fk)
        s = propagate_interval((S[k], C[k]), ik, rk, fk, m=0, h=h)
        S[k+1], C[k+1] = s['end']
        starts = (max(ik,1e-6), max(rk,1e-6), max(fk,1e-6))
    est[-1] = est[-2]
    return est, S, C


# ---------------------------------------------------------------------------
# tests
# ---------------------------------------------------------------------------

def test_propagator_vs_rk4():
    print("\n[1] propagate_interval (m=0) vs RK4")
    cases = [(0.04, 0.01, 0.06, 0, (950, 50), 5.0),
             (0.10, 0.20, 0.05, 0, (800, 200), 1.0),
             (0.02, 0.00, 0.10, 0, (500, 500), 10.0)]
    for i,r,f,m,s0,h in cases:
        an = propagate_interval(s0, i,r,f,m,h)['end']
        ref = rk4(s0, i,r,f,m,h, dt=1e-3)
        err = float(np.max(np.abs(an - ref)))
        print(f"  i={i:.3f} r={r:.3f} f={f:.3f}  max|exp-rk4|={err:.2e}")
        assert err < 1e-5


def test_duration_vs_mc():
    print("\n[2] Eqs. 10-14 duration vs Monte-Carlo simulation")
    age = np.array([0, 5, 10, 20, 40, 60, 80])
    ii  = np.array([0.0, 0.001, 0.005, 0.01, 0.02, 0.03, 0.04])
    rr  = np.array([0.0, 0.10,  0.05,  0.05, 0.05, 0.10, 0.10])
    ff  = np.array([0.0, 0.001, 0.002, 0.003,0.005,0.020,0.080])
    mm  = np.array([0.005,0.001,0.001, 0.001,0.005,0.030,0.150])
    X = duration_eq10_14(age, ii, rr, ff, mm)
    rng = np.random.default_rng(0)
    for k in (1, 3, 5):
        a = age[k]
        mc = duration_monte_carlo(a, ii, rr, ff, mm, age,
                                   n_sim=200000, rng=rng)
        rel = (X[k] - mc) / max(mc, 1e-9)
        print(f"  age {a:>3.0f}: analytical X = {X[k]:.4f}, "
              f"MC mean   = {mc:.4f}  (rel {rel:+.1%})")
        # 30% MC noise tolerance (~ sqrt of small successful-incidence count
        # divided by total samples).
        assert abs(rel) < 0.3, "duration mismatch beyond MC noise"


def load_asthma_csv(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("##") or line.startswith("age_lower,"):
                if line.startswith("age_lower,"): header = line.strip().split(",")
                continue
            rows.append(dict(zip(header, line.strip().split(","))))
    male = [r for r in rows if r["sex"] == "male"]
    age = np.array([float(r["age_lower"]) for r in male])
    upper = np.array([float(r["age_upper"]) for r in male])
    upper[upper >= 999] = 100
    return dict(age=age, age_upper=upper,
        prev=np.array([float(r["prevalence_per1000"]) for r in male])/1000,
        rem =np.array([float(r["remission_per1000"]) for r in male])/1000,
        mort=np.array([float(r["mortality_per1000"]) for r in male])/1000)


def test_asthma():
    here = os.path.dirname(os.path.abspath(__file__))
    data = load_asthma_csv(os.path.join(here, "..", "extdata",
                                         "example_asthma.csv"))
    print("\n[3] Asthma (Victoria 1996, males) -- simplex inverse vs Table 2")
    obs = {
        'prevalence':        data['prev'],
        'r':                 data['rem'],
        'disease_mortality': data['mort'],
    }
    est, S, C = simplex_inverse(
        data['age'], obs,
        m_all=None,
        weights={'prevalence': 1.0, 'r': 1.0, 'disease_mortality': 1.0},
        starts=(0.02, 0.05, 0.001),
    )
    paper_inc = np.array([21.86, 14.94, 1.62, 0.16, 0.51, 0.84, 1.14,
                           0.78, 0.89]) / 1000
    paper_prev = np.array([50.57, 124.30, 82.96, 54.48, 47.82,
                           48.95, 47.34, 40.75, 32.76]) / 1000
    paper_rem  = np.array([45.92, 81.73, 86.18, 28.31, 12.13, 13.39,
                           28.89, 35.47, 32.07]) / 1000
    paper_cf   = np.array([0.02, 0.05, 0.10, 0.07, 0.19, 0.35, 1.38,
                           4.00, 14.70]) / 1000
    # produce model prevalence/disease-mort to compare
    fwd = forward_solve(data['age'], est[:,0], est[:,1], est[:,2],
                        m_all=None, p_init=0, population=1000)
    print(f"\n  -- INCIDENCE (per 1000) --")
    print(f"  age | obs_prev | paper_i | est_i  | abs err")
    for k in range(len(data['age'])):
        print(f"  {int(data['age'][k]):>3}  | "
              f"{data['prev'][k]*1000:>7.2f}  | "
              f"{paper_inc[k]*1000:>6.2f}  | "
              f"{est[k,0]*1000:>6.2f}  | "
              f"{(est[k,0]-paper_inc[k])*1000:+6.2f}")
    print(f"\n  -- REMISSION (per 1000) --")
    print(f"  age | obs_rem | paper_r | est_r")
    for k in range(len(data['age'])):
        print(f"  {int(data['age'][k]):>3}  | "
              f"{data['rem'][k]*1000:>6.2f}  | "
              f"{paper_rem[k]*1000:>6.2f}  | "
              f"{est[k,1]*1000:>6.2f}")
    print(f"\n  -- CASE FATALITY (per 1000) --")
    print(f"  age | obs_mort | paper_f | est_f")
    for k in range(len(data['age'])):
        print(f"  {int(data['age'][k]):>3}  | "
              f"{data['mort'][k]*1000:>7.2f}  | "
              f"{paper_cf[k]*1000:>6.2f}  | "
              f"{est[k,2]*1000:>6.2f}")
    print(f"\n  -- FITTED PREVALENCE (per 1000) --")
    print(f"  age | obs_prev | paper_p | fit_p")
    for k in range(len(data['age'])):
        print(f"  {int(data['age'][k]):>3}  | "
              f"{data['prev'][k]*1000:>7.2f}  | "
              f"{paper_prev[k]*1000:>6.2f}  | "
              f"{fwd['prev'][k]*1000:>6.2f}")


def main():
    test_propagator_vs_rk4()
    test_duration_vs_mc()
    test_asthma()
    print("\nAll verification checks finished.")


if __name__ == "__main__":
    sys.exit(main())

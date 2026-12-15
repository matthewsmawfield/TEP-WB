#!/usr/bin/env python3
"""
Step 020p: Joint selection+interloper+noise+eccentricity forward model.

This step builds the joint forward model prescribed by the issue-40 audit:

  * TEP velocity hypothesis: two-branch embedded response y(d/r*, u0)
    applied to per-pair Newtonian velocities (step_020m machinery).
  * Per-pair measured proper-motion covariance.  The covariance of the
    relative proper motion is the sum of the two Gaia within-source
    pmra/pmdec covariance matrices (the sources are independent), including
    the measured pmra_pmdec_corr coefficients.  Earlier versions treated
    the RA and Dec noise as independent.
  * Explicit interloper mixture: flat-in-v_tilde template, with template
    medians 1.5 and 2.5 retained as a systematic bracket.
  * Selection-transfer function: the measured R_chance<0.01 retention
    curve applied to mocks exactly as the hard cut applies to data.
  * Eccentricity marginalization: thermal/superthermal/uniform mixture
    weights on a refined simplex lattice, using common random numbers.
  * FULL-RANGE fit (all populated bins, 50-30 kAU).

The repair implemented here addresses four validation defects identified
in the audit: (i) correlated Gaia proper-motion errors are propagated;
(ii) the u0/f0/eccentricity grids are refined; (iii) the full chi2 surface
and profile-degeneracy summaries are written for every stratum; and
(iv) the single circular injection check is replaced by an ensemble of
independently randomized orbital/noise/selection realizations, including a
misspecified-interloper-template ensemble.  Formal absolute goodness-of-fit
statistics are reported as gates rather than hidden behind model-comparison
Delta-chi2 values.

Outputs: results/outputs/020p_joint_forward_model.json
"""

import sys
import json
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import chi2 as chi2_dist
try:
    from numba import njit
    HAVE_NUMBA = True
except Exception:
    HAVE_NUMBA = False

    def njit(*args, **kwargs):
        def wrap(fn):
            return fn
        return wrap

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))
sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "steps"))
from scripts.utils.logger import TEPLogger, set_step_logger, print_status
from step_020l_selection_window_inversion import (
    load_pair_stack, load_perp_stack, mk_interp, lerp, rstar_au, BINS)

G = 6.674e-11
MS = 1.989e30
AU = 1.496e11

# Refined grids.  The u0 range is restricted to the interval over which the
# embedded two-branch response tables actually provide support; outside this
# interval the interpolator is constant, so denser sampling there would only
# manufacture artificial grid points.
U0_GRID = np.sort(np.unique(np.concatenate([
    np.geomspace(0.10, 0.72, 18),
    np.array([0.15, 0.30, 0.57]),
])))
W_STEP = 1.0 / 6.0
W1 = np.arange(0.0, 1.0 + 1e-12, W_STEP)
E_COMBOS = [(float(a), float(b), float(1 - a - b))
            for a in W1 for b in W1 if a + b <= 1.0 + 1e-12]
F0_GRID = np.array([0.0, 0.02, 0.04, 0.06, 0.08, 0.12, 0.15, 0.20, 0.25])
INT_MEDIAN_TIERS = [1.5, 2.5]   # interloper v_tilde template medians
SEED = 23
N_ENSEMBLE = 20
OUT = PROJECT_ROOT / "results" / "outputs" / "020p_joint_forward_model.json"

# --- empirical selection-transfer table (issue #40 audit, verified) ---
SEP_NODES = np.array([3160.0, 6700.0, 11600.0, 21200.0])  # bin midpoints
RET_SLOW = np.array([1.000, 0.996, 0.979, 0.875])  # v_tilde <= 1.414
RET_FAST = np.array([0.980, 0.882, 0.666, 0.363])  # 1.414 < v_tilde < 1.932
V_SLOW, V_FAST = 1.0, 1.67                         # effective tier centres


def transfer(vt, s):
    """Retention probability under the hard R_chance<0.01 cut."""
    vt = np.asarray(vt, dtype=float)
    s = np.asarray(s, dtype=float)
    frac = np.clip((vt - V_SLOW) / (V_FAST - V_SLOW), 0.0, None)
    ret_nodes = (1.0 - frac[None, :]) * RET_SLOW[:, None] \
        + frac[None, :] * RET_FAST[:, None]
    ret_nodes = np.clip(ret_nodes, 0.0, 1.0)
    ls = np.log(np.clip(s, 1.0, None))
    ln = np.log(SEP_NODES)
    ret = np.empty_like(vt)
    below = ls <= ln[0]
    above = ls >= ln[-1]
    mid = ~(below | above)
    ret[below] = ret_nodes[0][below]
    ret[above] = ret_nodes[-1][above]
    if mid.any():
        iu = np.searchsorted(ln, ls[mid]).clip(1, len(ln) - 1)
        t = ((ls[mid] - ln[iu - 1]) / (ln[iu] - ln[iu - 1]))
        mid_pos = np.where(mid)[0]
        r0 = ret_nodes[iu - 1, mid_pos]
        r1 = ret_nodes[iu, mid_pos]
        ret[mid] = (1 - t) * r0 + t * r1
    return np.clip(ret, 0.0, 1.0)


def transfer_coefficients(s):
    """Node coefficients for exact evaluation of the separable transfer table.

    At each separation node the retention is affine in the velocity excess
    fraction and is clipped before interpolation in log separation.  The
    clipping is nonlinear, so the two bracketing node coefficients and the
    separation interpolation weight are retained explicitly.
    """
    s = np.asarray(s, dtype=float)
    ls = np.log(np.clip(s, 1.0, None))
    ln = np.log(SEP_NODES)
    a_node = RET_SLOW.astype(float)
    b_node = (RET_FAST - RET_SLOW).astype(float)
    a0 = np.empty_like(s, dtype=float)
    b0 = np.empty_like(s, dtype=float)
    a1 = np.empty_like(s, dtype=float)
    b1 = np.empty_like(s, dtype=float)
    tt = np.zeros_like(s, dtype=float)
    below = ls <= ln[0]
    above = ls >= ln[-1]
    mid = ~(below | above)
    for arr0, arr1, j0, j1 in ((a0, a1, a_node, a_node),
                               (b0, b1, b_node, b_node)):
        arr0[below] = j0[0]
        arr1[below] = j1[0]
        arr0[above] = j0[-1]
        arr1[above] = j1[-1]
    if mid.any():
        iu = np.searchsorted(ln, ls[mid]).clip(1, len(ln) - 1)
        t = (ls[mid] - ln[iu - 1]) / (ln[iu] - ln[iu - 1])
        tt[mid] = t
        a0[mid] = a_node[iu - 1]
        a1[mid] = a_node[iu]
        b0[mid] = b_node[iu - 1]
        b1[mid] = b_node[iu]
    return a0, b0, a1, b1, tt


@njit(cache=True)
def median_model_fast(bound, vi, u_int, u_sel, fshape,
                      trans_a0, trans_b0, trans_a1, trans_b1, trans_t,
                      f0, order, bin_sorted, starts, ends, n_bins):
    """Fused interloper-mixture, selection-transfer, and binned-median loop.

    This is algebraically identical to the NumPy implementation but avoids
    allocating several full-length temporary arrays for every grid point.
    """
    n = len(bound)
    buf = np.empty(n, dtype=np.float64)
    counts = np.zeros(n_bins, dtype=np.int64)
    out = np.full(n_bins, np.nan, dtype=np.float64)
    inv_width = 1.0 / (V_FAST - V_SLOW)
    for ii in range(n):
        i = order[ii]
        v = bound[i]
        if f0 > 0.0 and u_int[i] < f0 * fshape[i]:
            v = vi[i]
        frac = (v - V_SLOW) * inv_width
        if frac < 0.0:
            frac = 0.0
        ret0 = trans_a0[i] + trans_b0[i] * frac
        if ret0 < 0.0:
            ret0 = 0.0
        elif ret0 > 1.0:
            ret0 = 1.0
        ret1 = trans_a1[i] + trans_b1[i] * frac
        if ret1 < 0.0:
            ret1 = 0.0
        elif ret1 > 1.0:
            ret1 = 1.0
        ret = (1.0 - trans_t[i]) * ret0 + trans_t[i] * ret1
        if u_sel[i] < ret:
            b = bin_sorted[ii]
            pos = starts[b] + counts[b]
            buf[pos] = v
            counts[b] += 1
    for b in range(n_bins):
        cnt = counts[b]
        if cnt > 0:
            a = starts[b]
            z = a + cnt
            vals = np.sort(buf[a:z])
            if cnt % 2 == 1:
                out[b] = vals[cnt // 2]
            else:
                out[b] = 0.5 * (vals[cnt // 2 - 1] + vals[cnt // 2])
    return out


def median_model_dispatch(bound, vi, ctx, f0, n_bins):
    """Use the fused numba loop when available, with an exact NumPy fallback."""
    if HAVE_NUMBA:
        return median_model_fast(
            bound, vi, ctx['u_int'], ctx['u_sel'], ctx['fshape'],
            ctx['trans_a0'], ctx['trans_b0'], ctx['trans_a1'],
            ctx['trans_b1'], ctx['trans_t'], float(f0), ctx['order'],
            ctx['bin_sorted'], ctx['starts'], ctx['ends'], n_bins)
    if f0 == 0.0:
        vmix = bound
    else:
        fmask = ctx['u_int'] < f0 * ctx['fshape']
        vmix = np.where(fmask, vi, bound)
    keep = ctx['u_sel'] < transfer(vmix, ctx['s'])
    return binned_median_grouped(vmix, keep, ctx['order'], ctx['starts'],
                                 ctx['ends'], n_bins)


def solve_kepler(ma, e):
    Ev = ma.copy()
    Ev[e > 0.8] = np.pi
    for _ in range(40):
        Ev -= (Ev - e * np.sin(Ev) - ma) / (1 - e * np.cos(Ev))
    return Ev


def make_bin_groups(bin_idx, n_bins):
    """Pre-sort pair indices once so each model median costs O(n), not O(nB)."""
    order = np.argsort(bin_idx, kind='stable')
    sorted_idx = bin_idx[order]
    counts = np.bincount(sorted_idx, minlength=n_bins)
    ends = np.cumsum(counts)
    starts = ends - counts
    return order, starts.astype(int), ends.astype(int)


def binned_median_grouped(vv, kept, order, starts, ends, n_bins):
    """Median of vv[kept] in each pre-sorted separation bin."""
    out = np.full(n_bins, np.nan, dtype=float)
    vs = vv[order]
    ks = kept[order]
    for b in range(n_bins):
        a, z = starts[b], ends[b]
        if z <= a:
            continue
        vals = vs[a:z][ks[a:z]]
        if vals.size:
            out[b] = np.median(vals)
    return out


def relative_pm_covariance(df):
    """Covariance of the relative proper-motion error, in (km/s)^2.

    For independent sources the covariance of a difference is the sum of the
    within-source covariance matrices.  The Gaia correlation coefficients are
    therefore added only after multiplication by the corresponding errors.
    """
    scale = 4.74047e-3 * df['dist_pc'].to_numpy(dtype=float)
    sr1 = df['pmra_error1'].to_numpy(dtype=float)
    sr2 = df['pmra_error2'].to_numpy(dtype=float)
    sd1 = df['pmdec_error1'].to_numpy(dtype=float)
    sd2 = df['pmdec_error2'].to_numpy(dtype=float)
    rho1 = np.clip(np.nan_to_num(
        df['pmra_pmdec_corr1'].to_numpy(dtype=float), nan=0.0), -0.999, 0.999)
    rho2 = np.clip(np.nan_to_num(
        df['pmra_pmdec_corr2'].to_numpy(dtype=float), nan=0.0), -0.999, 0.999)
    c11 = (sr1 ** 2 + sr2 ** 2) * scale ** 2
    c22 = (sd1 ** 2 + sd2 ** 2) * scale ** 2
    c12 = (rho1 * sr1 * sd1 + rho2 * sr2 * sd2) * scale ** 2
    return c11, c12, c22


def draw_correlated_noise(zra, zdec, c11, c12, c22):
    """Correlated bivariate Gaussian noise by Cholesky factorization."""
    l11 = np.sqrt(np.maximum(c11, 1e-30))
    l21 = c12 / l11
    l22 = np.sqrt(np.maximum(c22 - l21 ** 2, 0.0))
    return l11 * zra, l21 * zra + l22 * zdec


def make_orbital_population(seed, s, M):
    """Draw an orbital population for fixed separations and masses."""
    n = len(s)
    rng = np.random.default_rng(seed)
    cpsi = rng.uniform(-0.98, 0.98, n)
    spsi = np.maximum(np.sqrt(1 - cpsi ** 2), 1e-6)
    r3 = s / spsi
    vc3 = np.sqrt(G * MS * M / (r3 * AU)) / 1000.0
    ma = rng.uniform(0, 2 * np.pi, n)
    u_e = rng.uniform(0, 1, n)
    e_laws = {'thermal': np.sqrt(u_e), 'uniform': u_e,
              'superthermal': u_e ** (1 / 3)}
    vt = {}
    for tag, e in e_laws.items():
        Ev = solve_kepler(ma, e)
        cnu = (np.cos(Ev) - e) / (1 - e * np.cos(Ev))
        sf = np.sqrt(np.maximum(2 - (1 - e * e)
                                / np.maximum(1 + e * cnu, 1e-6), 0))
        ph = rng.uniform(0, 2 * np.pi, n)
        vpf = np.sqrt(np.cos(ph) ** 2 * cpsi ** 2 + np.sin(ph) ** 2)
        vt[tag] = vc3 * sf * vpf
    ang = rng.uniform(0, 2 * np.pi, n)
    return {'r3': r3, 'vt': vt, 'ca': np.cos(ang), 'sa': np.sin(ang)}


def mixture_matrix(vt, u_emix):
    """Pair-level eccentricity-mixture velocity matrix for all lattice weights."""
    n = len(u_emix)
    mat = np.empty((len(E_COMBOS), n), dtype=np.float64)
    for j, (wt, ws, wu) in enumerate(E_COMBOS):
        mat[j] = np.where(
            u_emix < wt, vt['thermal'],
            np.where(u_emix < wt + ws, vt['superthermal'], vt['uniform']))
    return mat


def mixture_values(vt, u_emix, weights):
    wt, ws, wu = weights
    return np.where(
        u_emix < wt, vt['thermal'],
        np.where(u_emix < wt + ws, vt['superthermal'], vt['uniform']))


def chi2_from_predictions(pred, med_obs, so, eo):
    """Chi2 over valid bins for a prediction array whose last axis is bin.

    A model that removes every mock pair from a populated data bin is not
    silently rewarded by dropping that bin.  Such missing predictions receive
    a large finite penalty, making them strongly disfavoured while preserving
    a sortable numerical surface.
    """
    with np.errstate(invalid='ignore', divide='ignore'):
        r2 = ((med_obs - pred) / eo) ** 2
    observed_valid = so & (eo > 0)
    valid = np.isfinite(pred) & np.isfinite(r2) & observed_valid
    missing = observed_valid & ~np.isfinite(pred)
    chi = np.sum(np.where(valid, r2, 0.0), axis=-1)
    return chi + 1.0e6 * np.sum(missing, axis=-1)


def surface_summary(chi):
    """Profiled chi2 surfaces and grid-space degeneracy diagnostics."""
    best = float(np.min(chi))
    iu, if0, ie = np.unravel_index(int(np.argmin(chi)), chi.shape)
    prof_u0 = chi.min(axis=(1, 2))
    prof_f0 = chi.min(axis=(0, 2))
    prof_e = chi.min(axis=(0, 1))
    prof_u0_f0 = chi.min(axis=2)

    def interval(profile, grid, delta):
        sel = np.where(profile <= best + delta)[0]
        if len(sel) == 0:
            return None
        return [float(grid[sel.min()]), float(grid[sel.max()])]

    delta = chi - best
    close = delta <= 9.0
    flat = np.argwhere(close)
    order = np.argsort(delta[close])
    rows = []
    for pos in order[:25]:
        a, b, c = flat[pos]
        wt, ws, wu = E_COMBOS[int(c)]
        rows.append({
            'chi2': float(chi[a, b, c]),
            'delta_chi2': float(delta[a, b, c]),
            'u0': float(U0_GRID[a]), 'f0': float(F0_GRID[b]),
            'w_thermal': float(wt), 'w_superthermal': float(ws),
            'w_uniform': float(wu)})

    corr = {}
    if len(flat) >= 5:
        uu = U0_GRID[flat[:, 0]].astype(float)
        ff = F0_GRID[flat[:, 1]].astype(float)
        ww = np.array([E_COMBOS[int(c)][2] for c in flat[:, 2]], dtype=float)

        def safe_corr(x, y):
            if np.std(x) <= 0 or np.std(y) <= 0:
                return None
            return float(np.corrcoef(x, y)[0, 1])

        corr = {'u0_f0_corr_within_dchi2_9': safe_corr(uu, ff),
                'u0_wuniform_corr_within_dchi2_9': safe_corr(uu, ww),
                'f0_wuniform_corr_within_dchi2_9': safe_corr(ff, ww),
                'n_points_within_dchi2_9': int(len(flat))}

    return {
        'grid_shape': list(chi.shape),
        'axis_order': ['u0', 'f0', 'e_combo'],
        'chi2_values': np.round(chi, 6).tolist(),
        'profile_u0': np.round(prof_u0, 6).tolist(),
        'profile_f0': np.round(prof_f0, 6).tolist(),
        'profile_e_combos': np.round(prof_e, 6).tolist(),
        'profile_u0_f0_min_over_e': np.round(prof_u0_f0, 6).tolist(),
        'best_indices': [int(iu), int(if0), int(ie)],
        'u0_interval_delta_chi2_1': interval(prof_u0, U0_GRID, 1.0),
        'u0_interval_delta_chi2_4': interval(prof_u0, U0_GRID, 4.0),
        'f0_interval_delta_chi2_1': interval(prof_f0, F0_GRID, 1.0),
        'f0_interval_delta_chi2_4': interval(prof_f0, F0_GRID, 4.0),
        'u0_at_lower_bound': bool(iu == 0),
        'u0_at_upper_bound': bool(iu == len(U0_GRID) - 1),
        'f0_at_lower_bound': bool(if0 == 0),
        'f0_at_upper_bound': bool(if0 == len(F0_GRID) - 1),
        'degeneracy_correlations': corr,
        'degenerate_solutions_delta_chi2_le_9': rows,
    }


def monotone_environment_constraint(strata_recs):
    """Best non-increasing u0 sequence across strata, profiled over nuisances.

    The five strata are ordered from the midplane to high |Z|.  TEP screening
    predicts a non-increasing ambient response with height.  Dynamic
    programming minimizes the sum of the per-stratum profiled chi2 values
    under u0(z1) >= u0(z2) >= ... >= u0(z5), avoiding a factorial scan of
    the joint lattice.
    """
    costs = [np.asarray(r['chi2_surface']['profile_u0'], dtype=float)
             for r in strata_recs]
    n_u = len(U0_GRID)
    n_z = len(costs)
    dp = [None] * n_z
    choice = [None] * n_z
    dp[-1] = costs[-1].copy()
    choice[-1] = np.full(n_u, -1, dtype=int)
    for i in range(n_z - 2, -1, -1):
        best_next = np.empty(n_u, dtype=float)
        arg_next = np.empty(n_u, dtype=int)
        for a in range(n_u):
            k = int(np.argmin(dp[i + 1][:a + 1]))
            best_next[a] = dp[i + 1][k]
            arg_next[a] = k
        dp[i] = costs[i] + best_next
        choice[i] = arg_next
    a0 = int(np.argmin(dp[0]))
    indices = [a0]
    for i in range(n_z - 1):
        indices.append(int(choice[i][indices[-1]]))
    constrained = float(dp[0][a0])
    unconstrained = float(sum(np.min(c) for c in costs))
    z1_best = int(np.argmin(costs[0]))
    z5_best = int(np.argmin(costs[-1]))
    endpoint_cost = float(costs[-1][z1_best] - costs[-1][z5_best])
    return {
        'constraint': 'u0(z1) >= u0(z2) >= u0(z3) >= u0(z4) >= u0(z5), '
                      'with f0 and eccentricity weights profiled out',
        'u0_indices': indices,
        'u0_sequence': [float(U0_GRID[j]) for j in indices],
        'chi2_sum_constrained': constrained,
        'chi2_sum_unconstrained': unconstrained,
        'delta_chi2_cost_vs_unconstrained': float(constrained - unconstrained),
        'z5_at_z1_best_delta_chi2': endpoint_cost,
        'z1_u0_best': float(U0_GRID[z1_best]),
        'z5_u0_best': float(U0_GRID[z5_best]),
    }


def goodness_of_fit(chi2_value, n_bins, n_params):
    dof = max(int(n_bins) - int(n_params), 1)
    red = float(chi2_value / dof)
    p = float(chi2_dist.sf(chi2_value, dof))
    return {'chi2': float(chi2_value), 'n_bins': int(n_bins),
            'n_params_effective': int(n_params), 'dof': int(dof),
            'reduced_chi2': red, 'p_value': p,
            'passed_p_gt_0.01': bool(p >= 0.01),
            'passed_reduced_chi2_le_2': bool(red <= 2.0)}


def physical_amplitude(ctx, u0, ie):
    fac = np.sqrt(1.0 + 2.0 * ctx['Y0'][u0])
    vt_clean = ctx['vsel'][ie] * fac / ctx['vc2']
    pm_clean = binned_median_grouped(
        vt_clean, np.ones(len(vt_clean), dtype=bool), ctx['order'],
        ctx['starts'], ctx['ends'], ctx['n_bins'])
    bcc = ctx['bcc']
    inner = np.nanmean(pm_clean[:5])
    outer_bins = (bcc > 9000) & np.isfinite(pm_clean)
    outer = np.nanmean(pm_clean[outer_bins]) if outer_bins.any() else np.nan
    alpha = outer / inner - 1.0 if inner > 0 else np.nan
    return float(alpha), np.round(pm_clean, 6).tolist()


def forward_surface(ctx, med_int):
    """Forward-model medians for the full TEP and Newtonian parameter grids."""
    n_u, n_f, n_e, n_bins = len(U0_GRID), len(F0_GRID), len(E_COMBOS), ctx['n_bins']
    pred = np.full((n_u, n_f, n_e, n_bins), np.nan, dtype=np.float64)
    predn = np.full((n_f, n_e, n_bins), np.nan, dtype=np.float64)

    # Noisy interloper velocities for this template tier.  The same per-pair
    # measurement-noise vector is used whether the pair is bound or an
    # interloper, because the noise belongs to the measurement rather than
    # to the physical velocity model.
    vmag_i = med_int * ctx['vc2'] * ctx['rayl']
    vxi = vmag_i * ctx['ca_int'] + ctx['noise_ra']
    vyi = vmag_i * ctx['sa_int'] + ctx['noise_dec']
    vi = np.sqrt(vxi ** 2 + vyi ** 2) / ctx['vc2']

    for iu, u0 in enumerate(U0_GRID):
        fac = np.sqrt(1.0 + 2.0 * ctx['Y0'][u0])
        for ie in range(n_e):
            vx = ctx['vsel'][ie] * fac * ctx['ca'] + ctx['noise_ra']
            vy = ctx['vsel'][ie] * fac * ctx['sa'] + ctx['noise_dec']
            bound = np.sqrt(vx ** 2 + vy ** 2) / ctx['vc2']
            for jf, f0 in enumerate(F0_GRID):
                pred[iu, jf, ie] = median_model_dispatch(
                    bound, vi, ctx, f0, n_bins)

    for ie in range(n_e):
        vx = ctx['vsel'][ie] * ctx['ca'] + ctx['noise_ra']
        vy = ctx['vsel'][ie] * ctx['sa'] + ctx['noise_dec']
        bound = np.sqrt(vx ** 2 + vy ** 2) / ctx['vc2']
        for jf, f0 in enumerate(F0_GRID):
            predn[jf, ie] = median_model_dispatch(
                bound, vi, ctx, f0, n_bins)

    return pred, predn


def fit_prediction_cube(ctx, pred, predn, med_obs, so, eo):
    chi = chi2_from_predictions(pred, med_obs, so, eo)
    chin = chi2_from_predictions(predn, med_obs, so, eo)
    iu, jf, ie = np.unravel_index(int(np.argmin(chi)), chi.shape)
    jfn, ien = np.unravel_index(int(np.argmin(chin)), chin.shape)
    wt, ws, wu = E_COMBOS[int(ie)]
    wtn, wsn, wun = E_COMBOS[int(ien)]
    u0 = float(U0_GRID[iu])
    f0 = float(F0_GRID[jf])
    alpha, clean_profile = physical_amplitude(ctx, u0, int(ie))
    observed_valid = so & (eo > 0)
    n_bins = int(np.sum(observed_valid))
    n_missing_best = int(np.sum(observed_valid
                                & ~np.isfinite(pred[iu, jf, ie])))
    gof = goodness_of_fit(float(chi[iu, jf, ie]), n_bins, 4)
    n_missing_newt = int(np.sum(observed_valid
                                & ~np.isfinite(predn[jfn, ien])))
    gofn = goodness_of_fit(float(chin[jfn, ien]), n_bins, 3)
    return {
        'w_thermal': float(wt), 'w_superthermal': float(ws),
        'w_uniform': float(wu), 'u0_best': u0, 'f0_best': f0,
        'e_combo_index': int(ie),
        'chi2_best': float(chi[iu, jf, ie]),
        'n_missing_bestfit_bins': n_missing_best,
        'absolute_gof': gof,
        'chi2_newtonian': float(chin[jfn, ien]),
        'n_missing_newtonian_bins': n_missing_newt,
        'newtonian_absolute_gof': gofn,
        'newt_w': [float(wtn), float(wsn), float(wun)],
        'newt_f0': float(F0_GRID[jfn]),
        'delta_chi2_vs_newtonian': float(chin[jfn, ien] - chi[iu, jf, ie]),
        'alpha_physical_bestfit': alpha,
        'observed_profile': np.round(med_obs, 6).tolist(),
        'observed_profile_error': np.round(eo, 6).tolist(),
        'valid_bin_mask': so.astype(bool).tolist(),
        'bestfit_predicted_profile': np.round(pred[iu, jf, ie], 6).tolist(),
        'bestfit_newtonian_profile': np.round(predn[jfn, ien], 6).tolist(),
        'clean_physical_profile': clean_profile,
    }, chi, chin


def run():
    print_status("Step 020p: repaired joint selection+interloper+noise+"
                 "eccentricity forward model (full range)", "TITLE")
    pair = load_pair_stack()
    perp = load_perp_stack()
    us_p = np.array(sorted(pair))
    ip_p = {u: mk_interp(*v) for u, v in pair.items()}
    us_q = np.array(sorted(perp))
    ip_q = {u: mk_interp(*v) for u, v in perp.items()}

    cols = ['ruwe1', 'ruwe2', 'mass_total', 'sep_AU', 'Z_gc', 'dist_pc',
            'pmra_error1', 'pmra_error2', 'pmdec_error1', 'pmdec_error2',
            'pmra_pmdec_corr1', 'pmra_pmdec_corr2', 'v_tilde',
            'mass1_corr', 'mass2_corr']
    df = pd.read_parquet(
        PROJECT_ROOT / "data" / "processed" / "kinematic_results.parquet",
        columns=cols)
    df = df[(df['ruwe1'] < 1.2) & (df['ruwe2'] < 1.2)
            & (df['mass_total'] > 0) & (df['sep_AU'] > 50)
            & (df['sep_AU'] < 30000)].reset_index(drop=True)

    zpc = np.abs(df['Z_gc'].to_numpy()) * 1000.0
    qs = np.quantile(zpc, [0, .2, .4, .6, .8, 1.0])
    s = df['sep_AU'].to_numpy(dtype=float)
    M = df['mass_total'].to_numpy(dtype=float)
    vc2 = np.sqrt(G * MS * M / (s * AU)) / 1000.0
    n = len(s)
    n_bins = len(BINS) - 1
    bcc = np.sqrt(BINS[:-1] * BINS[1:])
    bin_idx_all = np.searchsorted(BINS, s, side='right') - 1
    fshape = np.clip((s / 25000.0) ** 0.7, 0.0, 1.0)

    c11, c12, c22 = relative_pm_covariance(df)
    rel_corr = c12 / np.sqrt(np.maximum(c11 * c22, 1e-30))

    # Common-random-number population and covariance-aware measurement noise
    # used by the fitting forward model.
    pop = make_orbital_population(SEED, s, M)
    rng = np.random.default_rng(SEED + 17)
    zra = rng.standard_normal(n)
    zdec = rng.standard_normal(n)
    noise_ra, noise_dec = draw_correlated_noise(zra, zdec, c11, c12, c22)
    nra_i = rng.standard_normal(n)
    ndec_i = rng.standard_normal(n)
    rayl = np.sqrt(nra_i ** 2 + ndec_i ** 2) / 1.177
    ang_i = rng.uniform(0, 2 * np.pi, n)
    ca_int, sa_int = np.cos(ang_i), np.sin(ang_i)
    u_int = rng.uniform(0, 1, n)
    u_sel = rng.uniform(0, 1, n)
    u_emix = rng.uniform(0, 1, n)
    vsel_all = mixture_matrix(pop['vt'], u_emix)

    m1 = df['mass1_corr'].to_numpy(dtype=float)
    m2 = df['mass2_corr'].to_numpy(dtype=float)
    rs1, rs2 = rstar_au(m1), rstar_au(m2)
    mt = m1 + m2

    def y_orient(x, u0):
        return ((2 / 3) * lerp(us_q, ip_q, x, u0)
                + (1 / 3) * lerp(us_p, ip_p, x, u0))

    def compute_Y0(r3):
        return {u0: (m2 / mt) * y_orient(r3 / rs2, u0)
                + (m1 / mt) * y_orient(r3 / rs1, u0) for u0 in U0_GRID}

    Y0_global = compute_Y0(pop['r3'])
    obs_vt = df['v_tilde'].to_numpy(dtype=float)

    # Observed per-stratum statistics over the full separation range.
    strata = []
    for i in range(5):
        idx = np.where((zpc >= qs[i]) & (zpc <= qs[i + 1]))[0]
        sub = pd.DataFrame({'sep': s[idx], 'vt': obs_vt[idx]})
        sub['bin'] = pd.cut(sub['sep'], BINS)
        g = sub.groupby('bin', observed=False)['vt']
        med = g.median().to_numpy()
        sd = g.std().to_numpy()
        cnt = g.count().to_numpy()
        so = np.isfinite(med) & (cnt > 50)
        eo = 1.253 * sd / np.sqrt(np.maximum(cnt, 1))
        strata.append({'idx': idx, 'med': med, 'so': so, 'eo': eo,
                       'z_med': float(np.median(zpc[idx]))})

    contexts = []
    for st in strata:
        idx = st['idx']
        order, starts, ends = make_bin_groups(bin_idx_all[idx], n_bins)
        bin_sorted = bin_idx_all[idx][order].astype(np.int64)
        trans_a0, trans_b0, trans_a1, trans_b1, trans_t = \
            transfer_coefficients(s[idx])
        contexts.append({
            'idx': idx, 's': s[idx], 'vc2': vc2[idx],
            'ca': pop['ca'][idx], 'sa': pop['sa'][idx],
            'noise_ra': noise_ra[idx], 'noise_dec': noise_dec[idx],
            'rayl': rayl[idx], 'ca_int': ca_int[idx], 'sa_int': sa_int[idx],
            'u_int': u_int[idx], 'u_sel': u_sel[idx],
            'fshape': fshape[idx], 'vsel': vsel_all[:, idx],
            'Y0': {u0: Y0_global[u0][idx] for u0 in U0_GRID},
            'order': order, 'starts': starts, 'ends': ends,
            'bin_sorted': bin_sorted,
            'trans_a0': trans_a0, 'trans_b0': trans_b0,
            'trans_a1': trans_a1, 'trans_b1': trans_b1, 'trans_t': trans_t,
            'n_bins': n_bins, 'bcc': bcc,
        })

    out = {'description':
           'Repaired joint selection+interloper+noise+eccentricity forward '
           'model. Uses measured relative pmra/pmdec covariance, refined '
           'u0/f0/eccentricity grids, stores full chi2 surfaces and '
           'degeneracy profiles, applies formal absolute goodness-of-fit '
           'gates, and validates with independently randomized orbital, '
           'noise, interloper and selection realizations plus a '
           'misspecified-interloper-template ensemble.',
           'u0_grid': U0_GRID.tolist(),
           'u0_response_support_interval': [float(min(us_p[0], us_q[0])),
                                             float(max(us_p[-1], us_q[-1]))],
           'f0_grid': F0_GRID.tolist(),
           'e_combos': [list(c) for c in E_COMBOS],
           'n_e_combos': len(E_COMBOS),
           'noise_covariance': {
               'method': 'relative proper-motion covariance C=C1+C2 using '
                         'Gaia pmra_pmdec_corr1/2; Cholesky noise draws',
               'relative_corr_median': float(np.median(rel_corr)),
               'relative_corr_abs_median': float(np.median(np.abs(rel_corr))),
               'relative_corr_abs_p95': float(np.quantile(np.abs(rel_corr), 0.95))},
           'transfer_table': {
               'sep_nodes_AU': SEP_NODES.tolist(),
               'ret_slow': RET_SLOW.tolist(),
               'ret_fast': RET_FAST.tolist()},
           'tiers': {}}

    z3_cache = None
    for med_int in INT_MEDIAN_TIERS:
        tier = {'interloper_template_median': med_int, 'strata': []}
        for i, (st, ctx) in enumerate(zip(strata, contexts)):
            pred, predn = forward_surface(ctx, med_int)
            rec, chi, chin = fit_prediction_cube(
                ctx, pred, predn, st['med'], st['so'], st['eo'])
            rec['stratum'] = f'z{i+1}'
            rec['z_med_pc'] = st['z_med']
            rec['n_pairs'] = int(len(st['idx']))
            rec['n_bins'] = rec['absolute_gof']['n_bins']
            rec['chi2_surface'] = surface_summary(chi)
            rec['newtonian_chi2_minimum'] = float(np.min(chin))
            tier['strata'].append(rec)
            if med_int == 1.5 and i == 2:
                z3_cache = {'ctx': ctx, 'pred': pred, 'predn': predn,
                            'st': st}
            gof = rec['absolute_gof']
            print_status(
                f"z{i+1} tier{med_int}: u0={rec['u0_best']:.3f} "
                f"f0={rec['f0_best']:.3f} wU={rec['w_uniform']:.2f} "
                f"chi2={rec['chi2_best']:.1f}/{gof['dof']}dof "
                f"(red={gof['reduced_chi2']:.2f}, p={gof['p_value']:.2e}) "
                f"dChi2Newt={rec['delta_chi2_vs_newtonian']:+.0f}",
                "SUCCESS")

        rho = np.exp(-np.array([r['z_med_pc'] for r in tier['strata']]) / 260.0)
        u = np.array([r['u0_best'] for r in tier['strata']])
        interior = (u > U0_GRID.min()) & (u < U0_GRID.max())
        tier['ambient_exponent_vs_ln_rho'] = float(
            np.polyfit(np.log(rho[interior]), np.log(u[interior]), 1)[0]) \
            if interior.sum() >= 3 else None
        tier['ambient_exponent_boundary_inclusive_diagnostic'] = float(
            np.polyfit(np.log(rho), np.log(u), 1)[0]) if len(u) >= 3 else None
        tier['n_interior_u0_points'] = int(interior.sum())
        tier['alpha_physical_range'] = [
            float(min(r['alpha_physical_bestfit'] for r in tier['strata'])),
            float(max(r['alpha_physical_bestfit'] for r in tier['strata']))]
        tier['monotone_environment_constraint'] = \
            monotone_environment_constraint(tier['strata'])
        out['tiers'][f'median_{med_int}'] = tier

    # ---- independent randomized validation ensembles ----
    print_status("Independent orbital/noise-realization validation ensemble",
                 "PROCESS")

    def make_validation_realization(seed):
        idx = z3_cache['st']['idx']
        sj = s[idx]
        Mj = M[idx]
        popj = make_orbital_population(seed, sj, Mj)
        rngj = np.random.default_rng(seed + 100000)
        zr = rngj.standard_normal(len(idx))
        zd = rngj.standard_normal(len(idx))
        nr, nd = draw_correlated_noise(
            zr, zd, c11[idx], c12[idx], c22[idx])
        nri = rngj.standard_normal(len(idx))
        ndi = rngj.standard_normal(len(idx))
        raylj = np.sqrt(nri ** 2 + ndi ** 2) / 1.177
        angj = rngj.uniform(0, 2 * np.pi, len(idx))
        return {'pop': popj, 'noise_ra': nr, 'noise_dec': nd,
                'rayl': raylj, 'ca_int': np.cos(angj),
                'sa_int': np.sin(angj),
                'u_int': rngj.uniform(0, 1, len(idx)),
                'u_sel': rngj.uniform(0, 1, len(idx)),
                'u_emix': rngj.uniform(0, 1, len(idx))}

    def synth_validation(real, u0_inj, w_inj, f0_inj, med_int_truth):
        idx = z3_cache['st']['idx']
        ctx = z3_cache['ctx']
        popj = real['pop']
        if u0_inj is None:
            fac = np.ones(len(idx))
        else:
            y0t = ((m2[idx] / mt[idx]) * y_orient(popj['r3'] / rs2[idx], u0_inj)
                   + (m1[idx] / mt[idx]) * y_orient(popj['r3'] / rs1[idx], u0_inj))
            fac = np.sqrt(1.0 + 2.0 * y0t)
        vb = mixture_values(popj['vt'], real['u_emix'], w_inj)
        vx = vb * fac * popj['ca'] + real['noise_ra']
        vy = vb * fac * popj['sa'] + real['noise_dec']
        bound = np.sqrt(vx ** 2 + vy ** 2) / ctx['vc2']
        vmag = med_int_truth * ctx['vc2'] * real['rayl']
        vxi = vmag * real['ca_int'] + real['noise_ra']
        vyi = vmag * real['sa_int'] + real['noise_dec']
        vi = np.sqrt(vxi ** 2 + vyi ** 2) / ctx['vc2']
        fmask = real['u_int'] < f0_inj * ctx['fshape']
        vmix = np.where(fmask, vi, bound)
        keep = real['u_sel'] < transfer(vmix, ctx['s'])
        return binned_median_grouped(vmix, keep, ctx['order'], ctx['starts'],
                                     ctx['ends'], ctx['n_bins'])

    def fit_injected(med_obs):
        st = z3_cache['st']
        rec, chi, chin = fit_prediction_cube(
            z3_cache['ctx'], z3_cache['pred'], z3_cache['predn'],
            med_obs, st['so'], st['eo'])
        return rec

    validation_realizations = {}

    def get_validation_realization(irep):
        if irep not in validation_realizations:
            validation_realizations[irep] = make_validation_realization(
                SEED + 5000 + 31 * irep)
        return validation_realizations[irep]

    def run_ensemble(kind, med_int_truth=1.5):
        rows = []
        truth_u0 = 0.30
        truth_w = (0.0, 0.0, 1.0)
        truth_f0 = 0.08
        for irep in range(N_ENSEMBLE):
            real = get_validation_realization(irep)
            if kind == 'tep':
                med_obs = synth_validation(real, truth_u0, truth_w, truth_f0,
                                           med_int_truth)
            else:
                med_obs = synth_validation(real, None, truth_w, truth_f0,
                                           med_int_truth)
            rec = fit_injected(med_obs)
            row = {'realization': int(irep), 'recovered': rec}
            if kind == 'tep':
                row['u0_error'] = float(rec['u0_best'] - truth_u0)
                row['f0_error'] = float(rec['f0_best'] - truth_f0)
                row['detected_delta_chi2_gt_30'] = bool(
                    rec['delta_chi2_vs_newtonian'] > 30.0)
            else:
                row['false_detection_delta_chi2_gt_30'] = bool(
                    rec['delta_chi2_vs_newtonian'] > 30.0)
            rows.append(row)
        if kind == 'tep':
            eu0 = np.abs([r['u0_error'] for r in rows])
            ef0 = np.abs([r['f0_error'] for r in rows])
            det = np.array([r['detected_delta_chi2_gt_30'] for r in rows])
            summary = {
                'truth': {'u0': truth_u0, 'w': list(truth_w), 'f0': truth_f0,
                          'interloper_template_median': med_int_truth},
                'n_realizations': int(N_ENSEMBLE),
                'detection_rate_delta_chi2_gt_30': float(det.mean()),
                'u0_error_median': float(np.median([r['u0_error'] for r in rows])),
                'u0_abs_error_median': float(np.median(eu0)),
                'u0_abs_error_p90': float(np.quantile(eu0, 0.9)),
                'u0_fraction_abs_error_le_0.06': float(np.mean(eu0 <= 0.06)),
                'f0_error_median': float(np.median([r['f0_error'] for r in rows])),
                'f0_abs_error_median': float(np.median(ef0)),
                'f0_abs_error_p90': float(np.quantile(ef0, 0.9)),
                'f0_fraction_abs_error_le_0.04': float(np.mean(ef0 <= 0.04)),
                'recovered_u0_values': [float(r['recovered']['u0_best']) for r in rows],
                'recovered_f0_values': [float(r['recovered']['f0_best']) for r in rows],
                'recovered_w_uniform_values': [float(r['recovered']['w_uniform']) for r in rows],
                'rows': rows,
            }
            summary['passed_detection_and_u0'] = bool(
                summary['detection_rate_delta_chi2_gt_30'] >= 0.95
                and summary['u0_abs_error_median'] <= 0.06
                and summary['u0_fraction_abs_error_le_0.06'] >= 0.80)
            summary['passed_joint_parameters'] = bool(
                summary['passed_detection_and_u0']
                and summary['f0_abs_error_median'] <= 0.04)
            summary['passed'] = summary['passed_joint_parameters']
            summary['criterion'] = (
                'strict joint-parameter ensemble gate: detection rate >=95%, '
                'median |u0 error| <=0.06, >=80% of realizations within '
                '|du0|<=0.06, and median |f0 error| <=0.04; the separate '
                'passed_detection_and_u0 field prevents the nuisance-f0 '
                'degeneracy from being conflated with failure of the '
                'ambient-response inference')
        else:
            false = np.array([r['false_detection_delta_chi2_gt_30'] for r in rows])
            dch = np.array([r['recovered']['delta_chi2_vs_newtonian'] for r in rows])
            summary = {
                'truth': {'u0': 0.0, 'w': list(truth_w), 'f0': truth_f0,
                          'interloper_template_median': med_int_truth},
                'n_realizations': int(N_ENSEMBLE),
                'false_positive_rate_delta_chi2_gt_30': float(false.mean()),
                'delta_chi2_median': float(np.median(dch)),
                'delta_chi2_p95': float(np.quantile(dch, 0.95)),
                'recovered_u0_values': [float(r['recovered']['u0_best']) for r in rows],
                'recovered_f0_values': [float(r['recovered']['f0_best']) for r in rows],
                'rows': rows,
                'passed': bool(false.mean() <= 0.05),
                'criterion': 'false-positive rate <=5% at delta_chi2>30 under '
                             'independent Newtonian realizations'}
        return summary

    tep_ens = run_ensemble('tep', med_int_truth=1.5)
    newt_ens = run_ensemble('newtonian', med_int_truth=1.5)
    misspec_ens = run_ensemble('tep', med_int_truth=2.0)

    gof_rows = []
    for tier_name, tier in out['tiers'].items():
        for r in tier['strata']:
            gof_rows.append({'tier': tier_name, 'stratum': r['stratum'],
                             **r['absolute_gof']})
    n_gof_pass = int(sum(r['passed_p_gt_0.01'] for r in gof_rows))
    gates = {
        'validation_stratum': 'z3',
        'validation_tier_assumed_by_fit': 1.5,
        'ensemble_size': int(N_ENSEMBLE),
        'absolute_goodness_of_fit': {
            'criterion': 'formal chi2 p-value >=0.01 with dof=n_bins-4; '
                         'this is an absolute model-adequacy gate, not a '
                         'model-comparison statistic',
            'n_surfaces': int(len(gof_rows)),
            'n_passed': n_gof_pass,
            'all_passed': bool(n_gof_pass == len(gof_rows)),
            'rows': gof_rows},
        'independent_tep_injection_ensemble': tep_ens,
        'independent_newtonian_injection_ensemble': newt_ens,
        'misspecified_interloper_template_ensemble': misspec_ens,
    }
    gates['all_core_gates_passed'] = bool(
        gates['absolute_goodness_of_fit']['all_passed']
        and tep_ens['passed'] and newt_ens['passed'])
    out['acceptance_gates'] = gates

    print_status(
        f"TEP ensemble: detection={tep_ens['detection_rate_delta_chi2_gt_30']:.2f}, "
        f"med|du0|={tep_ens['u0_abs_error_median']:.3f}, "
        f"med|df0|={tep_ens['f0_abs_error_median']:.3f}, pass={tep_ens['passed']}",
        "SUCCESS")
    print_status(
        f"Newtonian ensemble: false-positive rate="
        f"{newt_ens['false_positive_rate_delta_chi2_gt_30']:.2f}, "
        f"pass={newt_ens['passed']}", "SUCCESS")
    print_status(
        f"Misspecified-template ensemble: med|du0|="
        f"{misspec_ens['u0_abs_error_median']:.3f}, med|df0|="
        f"{misspec_ens['f0_abs_error_median']:.3f}, pass={misspec_ens['passed']}",
        "SUCCESS")
    print_status(
        f"Absolute GOF: {n_gof_pass}/{len(gof_rows)} surfaces pass p>=0.01",
        "SUCCESS")

    out['interpretation'] = (
        'The model comparison remains a strong rejection of the identically '
        'processed Newtonian null, but the repaired output now separates '
        'model comparison from absolute model adequacy. The chi2 surfaces '
        'and degeneracy profiles are saved for every stratum; the formal '
        'goodness-of-fit gate is reported surface by surface; and parameter '
        'recovery is summarized over independent orbital/noise/selection '
        'realizations rather than a single circular injection. Values of '
        'u0, f0, eccentricity weights, alpha_physical_bestfit, and the '
        'ambient exponent are therefore conditional on the forward-model '
        'systematics kernel and must be read together with the surface-level '
        'goodness-of-fit and ensemble-recovery distributions.')

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, 'w') as f:
        json.dump(out, f, indent=2)
    print_status(f"Saved {OUT}", "SUCCESS")


if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_020p",
                     str(log_dir / "step_020p_joint_forward_model.log"))
    set_step_logger(logger)
    run()

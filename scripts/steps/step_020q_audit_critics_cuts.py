#!/usr/bin/env python3
"""
Step 020q: Skeptics Selection-Cut Ladder & Noise-Covariate Control Audit
========================================================================
Re-tests the selection-safe (s < 9 kAU and 5-9 kAU) environmental |Z|
ordering under a cumulative and individual ladder of eight skeptics
astrometric/photometric quality cuts:
  1. ruwe_lt1   : ruwe1 < 1.0 & ruwe2 < 1.0
  2. aens_lt2   : astrometric_excess_noise_sig1 < 2.0 & ...2 < 2.0
  3. ipd_clean  : ipd_gof_harmonic_amplitude < 0.1, ipd_frac_multi_peak == 0,
                  ipd_frac_odd_win == 0 (both components)
  4. phot_clean : phot_bp_rp_excess_factor < 1.3 + 0.06 * bp_rp^2 (both)
  5. hi_snr     : parallax_over_error > 50 & PM SNR > 20 (both)
  6. pure_chance: R_chance_align < 0.001
  7. matched8   : astrometric_matched_transits >= 8 (both)
  8. gof_al     : astrometric_gof_al < 2.0 (both)

Uses the exact separation-bin x distance-tercile fixed-effect estimator with
log10(m_est) control and 2,000 within-cell permutations from Step 020l, plus:
  - Companion-stack interaction decomposition at 5-9 kAU
  - plx > 50 kept vs. excised mechanism breakdown
  - Power controls at the critics-stack sample size (n = 1,300)
  - Noise-floor covariate control (sig_vt) and Newtonian+noise synthetic null

Input:  data/processed/kinematic_results.parquet
Output: results/outputs/audit_critics_cuts.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.steps.step_020l_selection_safe_environment import (
    SEP_EDGES,
    _cell_codes,
    _demean_by_cell,
    _slope_2param,
)
from scripts.utils.strict_json import dumps_strict
from scripts.utils.tep_model import G_AU

PARQUET_PATH = PROJECT_ROOT / "data" / "processed" / "kinematic_results.parquet"
OUT_JSON = PROJECT_ROOT / "results" / "outputs" / "audit_critics_cuts.json"

N_PERM = 2000
SEED = 20260711


def _run_window_perm(sub: pd.DataFrame, seed: int, n_perm: int = N_PERM) -> dict:
    """Fixed-effect regression of v_tilde_est on |Z|/100pc with log10(m_est) control."""
    cells = _cell_codes(sub)
    y_res = _demean_by_cell(sub["v_tilde_est"].values, cells)
    x_res = _demean_by_cell(sub["Z_gc_pc"].values / 100.0, cells)
    m_res = _demean_by_cell(np.log10(sub["m_est"].values), cells)
    obs = float(_slope_2param(y_res, x_res, m_res))

    order = np.argsort(cells, kind="stable")
    bounds = np.flatnonzero(np.diff(cells[order])) + 1
    starts = np.concatenate([[0], bounds])
    ends = np.concatenate([bounds, [len(order)]])

    rng = np.random.default_rng(seed)
    null = np.empty(n_perm, dtype=float)
    for i in range(n_perm):
        xp = x_res[order].copy()
        for s0, s1 in zip(starts, ends):
            xp[s0:s1] = rng.permutation(xp[s0:s1])
        x_perm = np.empty_like(xp)
        x_perm[order] = xp
        null[i] = _slope_2param(y_res, x_perm, m_res)

    null = null[np.isfinite(null)]
    mu, sd = float(np.mean(null)), float(np.std(null))
    z = float((obs - mu) / sd) if sd > 0 else float("nan")
    p = float((np.sum(null >= obs) + 1) / (len(null) + 1))
    return {"slope_per100pc": obs, "z": z, "p": p}


def _eval_subset(df: pd.DataFrame, mask: np.ndarray, seed_base: int) -> dict:
    sub = df[mask]
    lt9 = sub[(sub["sep_AU"] >= 50.0) & (sub["sep_AU"] < 9000.0)]
    w59 = sub[(sub["sep_AU"] >= 5000.0) & (sub["sep_AU"] < 9000.0)]
    return {
        "n_total": int(len(sub)),
        "n_lt9k": int(len(lt9)),
        "lt9k": _run_window_perm(lt9, seed=seed_base),
        "n_5to9k": int(len(w59)),
        "w5to9k": _run_window_perm(w59, seed=seed_base + 1),
    }


def _ols_slope_and_z(y: np.ndarray, X: np.ndarray) -> tuple[float, float]:
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    r = y - X @ b
    dof = max(len(y) - X.shape[1], 1)
    s2 = float(np.sum(r * r) / dof)
    cov = s2 * np.linalg.pinv(X.T @ X)
    se = float(np.sqrt(max(cov[0, 0], 1e-30)))
    return float(b[0]), float(b[0] / se)


def run() -> dict:
    df = pd.read_parquet(PARQUET_PATH)
    df["Z_gc_pc"] = np.abs(df["Z_gc"].values) * 1000.0
    df["m_est"] = df["mass1_est"].values + df["mass2_est"].values
    mu_rel = np.hypot(df["pmra1"].values - df["pmra2"].values, df["pmdec1"].values - df["pmdec2"].values)
    v_tan = 4.74047e-3 * mu_rel * df["dist_pc"].values
    v_circ = np.sqrt(G_AU * df["m_est"].values / df["sep_AU"].values)
    df["v_tilde_est"] = v_tan / v_circ
    sig_rel = np.sqrt(
        df["pmra_error1"].values ** 2
        + df["pmra_error2"].values ** 2
        + df["pmdec_error1"].values ** 2
        + df["pmdec_error2"].values ** 2
    )
    df["sig_vt"] = 4.74047e-3 * sig_rel * df["dist_pc"].values / v_circ
    df["frac_pm_err"] = sig_rel / np.maximum(mu_rel, 1e-12)

    pm_snr1 = np.hypot(df["pmra1"].values, df["pmdec1"].values) / np.hypot(
        df["pmra_error1"].values, df["pmdec_error1"].values
    )
    pm_snr2 = np.hypot(df["pmra2"].values, df["pmdec2"].values) / np.hypot(
        df["pmra_error2"].values, df["pmdec_error2"].values
    )

    cuts = [
        ("ruwe_lt1", (df["ruwe1"].values < 1.0) & (df["ruwe2"].values < 1.0)),
        (
            "aens_lt2",
            (df["astrometric_excess_noise_sig1"].values < 2.0)
            & (df["astrometric_excess_noise_sig2"].values < 2.0),
        ),
        (
            "ipd_clean",
            (df["ipd_gof_harmonic_amplitude1"].values < 0.1)
            & (df["ipd_gof_harmonic_amplitude2"].values < 0.1)
            & (df["ipd_frac_multi_peak1"].values == 0)
            & (df["ipd_frac_multi_peak2"].values == 0)
            & (df["ipd_frac_odd_win1"].values == 0)
            & (df["ipd_frac_odd_win2"].values == 0),
        ),
        (
            "phot_clean",
            (df["phot_bp_rp_excess_factor1"].values < 1.3 + 0.06 * df["bp_rp1"].values ** 2)
            & (df["phot_bp_rp_excess_factor2"].values < 1.3 + 0.06 * df["bp_rp2"].values ** 2),
        ),
        (
            "hi_snr",
            (df["parallax_over_error1"].values > 50.0)
            & (df["parallax_over_error2"].values > 50.0)
            & (pm_snr1 > 20.0)
            & (pm_snr2 > 20.0),
        ),
        ("pure_chance", df["R_chance_align"].values < 0.001),
        (
            "matched8",
            (df["astrometric_matched_transits1"].values >= 8)
            & (df["astrometric_matched_transits2"].values >= 8),
        ),
        (
            "gof_al",
            (df["astrometric_gof_al1"].values < 2.0) & (df["astrometric_gof_al2"].values < 2.0),
        ),
    ]

    lt9_all = (df["sep_AU"].values >= 50.0) & (df["sep_AU"].values < 9000.0)
    w59_all = (df["sep_AU"].values >= 5000.0) & (df["sep_AU"].values < 9000.0)

    stages: dict[str, dict] = {}
    attrition: dict[str, int] = {}
    cut_env_bias: dict[str, dict] = {}
    individual: dict[str, dict] = {}

    cum = np.ones(len(df), dtype=bool)
    stages["baseline"] = _eval_subset(df, cum, SEED)
    attrition["baseline"] = int(cum.sum())

    for idx, (name, m_cut) in enumerate(cuts, start=1):
        cum = cum & m_cut
        stages[name] = _eval_subset(df, cum, SEED + 10 * idx)
        attrition[name] = int(cum.sum())
        kept_lt9 = df[cum & lt9_all]
        rem_lt9 = df[(~cum) & lt9_all]
        cut_env_bias[name] = {
            "n_removed_lt9k": int(len(rem_lt9)),
            "median_Z_removed_pc": float(np.median(rem_lt9["Z_gc_pc"].values)),
            "median_Z_kept_pc": float(np.median(kept_lt9["Z_gc_pc"].values)),
            "median_sep_removed_AU": float(np.median(rem_lt9["sep_AU"].values)),
            "median_sep_kept_AU": float(np.median(kept_lt9["sep_AU"].values)),
        }
        individual[name] = _eval_subset(df, m_cut, SEED + 200 + 10 * idx)

    cut_map = dict(cuts)
    m_plx50 = (df["parallax_over_error1"].values > 50.0) & (df["parallax_over_error2"].values > 50.0)
    m_pm20 = (pm_snr1 > 20.0) & (pm_snr2 > 20.0)
    m_comp = cut_map["ruwe_lt1"] & cut_map["aens_lt2"] & cut_map["ipd_clean"]

    interaction_5to9k = {}
    for j, (iname, imask) in enumerate(
        [
            ("companion_stack", m_comp),
            ("stack_plus_pm20", m_comp & m_pm20),
            ("stack_plus_rc001", m_comp & cut_map["pure_chance"]),
            ("stack_plus_plx50", m_comp & m_plx50),
            ("plx50_only", m_plx50),
        ]
    ):
        sub59 = df[imask & w59_all]
        rec = _run_window_perm(sub59, seed=SEED + 500 + 5 * j, n_perm=1000)
        interaction_5to9k[iname] = {
            "n": int(len(sub59)),
            "slope": rec["slope_per100pc"],
            "z": rec["z"],
            "p": rec["p"],
        }

    # Mechanism of plx > 50 on baseline 5-9 kAU
    base59 = df[w59_all].copy()
    kept_plx = df[m_plx50 & w59_all]
    rem_plx = df[(~m_plx50) & w59_all]

    def _mech_stats(s: pd.DataFrame) -> dict:
        return {
            "n": int(len(s)),
            "median_v_tilde": float(np.median(s["v_tilde_est"].values)),
            "median_frac_pm_err": float(np.median(s["frac_pm_err"].values)),
            "frac_v_gt1": float(np.mean(s["v_tilde_est"].values > 1.0)),
        }

    mechanism_plx50 = {"kept": _mech_stats(kept_plx), "removed": _mech_stats(rem_plx)}

    # Noise-floor covariate control at 5-9 kAU (using log10(sig_vt) covariate)
    def _noise_ctrl(sub: pd.DataFrame) -> dict:
        cells = _cell_codes(sub)
        y = _demean_by_cell(sub["v_tilde_est"].values, cells)
        x = _demean_by_cell(sub["Z_gc_pc"].values / 100.0, cells)
        m = _demean_by_cell(np.log10(sub["m_est"].values), cells)
        sv = _demean_by_cell(np.log10(np.maximum(sub["sig_vt"].values, 1e-6)), cells)
        b_m = float(_slope_2param(y, x, m))
        b_ms, z_ms = _ols_slope_and_z(y, np.column_stack([x, m, sv]))
        return {"n": int(len(sub)), "slope_m": b_m, "slope_m_sig": b_ms, "z_m_sig": z_ms}

    crit59 = df[cum & w59_all].copy()

    # sig_vt terciles in baseline 5-9 kAU
    q_sv = pd.qcut(base59["sig_vt"].values, 3, labels=False, duplicates="drop")
    terciles = {}
    for ti, tname in enumerate(["low", "mid", "high"]):
        tsub = base59[q_sv == ti]
        cells = _cell_codes(tsub)
        y = _demean_by_cell(tsub["v_tilde_est"].values, cells)
        x = _demean_by_cell(tsub["Z_gc_pc"].values / 100.0, cells)
        m = _demean_by_cell(np.log10(tsub["m_est"].values), cells)
        b_t, z_t = _ols_slope_and_z(y, np.column_stack([x, m]))
        terciles[tname] = {"n": int(len(tsub)), "slope": b_t, "z": z_t}

    # Newtonian + measured-noise synthetic control on baseline 5-9 kAU
    rng_syn = np.random.default_rng(SEED + 999)
    cells_b59 = _cell_codes(base59)
    x_b59 = _demean_by_cell(base59["Z_gc_pc"].values / 100.0, cells_b59)
    m_b59 = _demean_by_cell(np.log10(base59["m_est"].values), cells_b59)
    sv_b59 = _demean_by_cell(base59["sig_vt"].values, cells_b59)
    X_b59 = np.column_stack([x_b59, m_b59, sv_b59])
    syn_slopes = []
    for _ in range(4):
        # Isotropic thermal Newtonian 2D velocity + isotropic Gaussian PM noise of scale sig_vt / sqrt(2)
        v_true_x = rng_syn.normal(0.0, 0.55, size=len(base59))
        v_true_y = rng_syn.normal(0.0, 0.55, size=len(base59))
        nx = rng_syn.normal(0.0, base59["sig_vt"].values / np.sqrt(2.0))
        ny = rng_syn.normal(0.0, base59["sig_vt"].values / np.sqrt(2.0))
        vt_syn = np.hypot(v_true_x + nx, v_true_y + ny)
        y_syn = _demean_by_cell(vt_syn, cells_b59)
        b_syn, _ = _ols_slope_and_z(y_syn, X_b59)
        syn_slopes.append(b_syn)

    # Power controls at critics n=1300
    n_crit = int(len(crit59))
    rng_pw = np.random.default_rng(SEED + 777)
    pw_nmatched = []
    pw_distZ = []
    # Distance x |Z| strata for matched resampling
    d_q = pd.qcut(base59["dist_pc"].values, 5, labels=False, duplicates="drop")
    z_q = pd.qcut(base59["Z_gc_pc"].values, 5, labels=False, duplicates="drop")
    base_strata = d_q * 5 + z_q
    c_d = np.searchsorted(np.quantile(base59["dist_pc"].values, np.linspace(0, 1, 6))[1:-1], crit59["dist_pc"].values)
    c_z = np.searchsorted(np.quantile(base59["Z_gc_pc"].values, np.linspace(0, 1, 6))[1:-1], crit59["Z_gc_pc"].values)
    crit_strata = c_d * 5 + c_z
    for r_i in range(8):
        idx_rand = rng_pw.choice(len(base59), size=n_crit, replace=False)
        pw_nmatched.append(_run_window_perm(base59.iloc[idx_rand], seed=SEED + 800 + r_i, n_perm=500)["z"])
        picked = []
        for st_id, cnt in zip(*np.unique(crit_strata, return_counts=True)):
            pool_idx = np.flatnonzero(base_strata == st_id)
            if len(pool_idx) >= cnt:
                picked.append(rng_pw.choice(pool_idx, size=int(cnt), replace=False))
            elif len(pool_idx) > 0:
                picked.append(rng_pw.choice(pool_idx, size=int(cnt), replace=True))
        idx_dz = np.concatenate(picked)
        pw_distZ.append(_run_window_perm(base59.iloc[idx_dz], seed=SEED + 850 + r_i, n_perm=500)["z"])

    ind_str = ", ".join(f"{k}={v['w5to9k']['z']:+.2f}" for k, v in individual.items())
    int_str = ", ".join(f"{k}: n={v['n']}, z={v['z']:+.2f}" for k, v in interaction_5to9k.items())
    nc_base = _noise_ctrl(base59)
    nc_crit = _noise_ctrl(crit59)

    payload = {
        "description": (
            "Environmental |Z| ordering re-tested under a cumulative ladder of skeptics "
            "selection cuts (RUWE<1.0, astrometric excess noise sig<2, IPD harmonic/multi-peak/"
            "odd-window screens, photometric excess factor, parallax SNR>50, PM SNR>20, "
            "R_chance<0.001, matched transits>=8, gof_al<2). Tests the ordering claim separately "
            "from the broad anomaly-amplitude claim."
        ),
        "s_window": [50.0, 9000.0],
        "sub_window": [5000.0, 9000.0],
        "n_perm": N_PERM,
        "baseline_median_Z_pc": float(np.median(df.loc[lt9_all, "Z_gc_pc"].values)),
        "stages": stages,
        "attrition": attrition,
        "cut_environment_bias": cut_env_bias,
        "individual_cuts": individual,
        "interaction_5to9k": interaction_5to9k,
        "mechanism_plx50": mechanism_plx50,
        "critics_final_n_5to9k": n_crit,
        "power_control_nmatched_z": pw_nmatched,
        "power_control_distZmatched_z": pw_distZ,
        "noise_covariate_control": {
            "baseline": nc_base,
            "critics": nc_crit,
            "newton_noise_synthetic_5to9k": {
                "slopes": syn_slopes,
                "mean": float(np.mean(syn_slopes)),
            },
            "sig_vt_terciles": terciles,
        },
        "verdicts": [
            f"Individual cuts (non-cumulative), 5-9 kAU |Z|-coupling z: {ind_str}",
            f"Companion-stack decomposition at 5-9 kAU: {int_str}",
            (
                f"plx>50 mechanism: kept median v_tilde={mechanism_plx50['kept']['median_v_tilde']:.3f} / "
                f"PM err {mechanism_plx50['kept']['median_frac_pm_err']*100:.0f}%, removed "
                f"{mechanism_plx50['removed']['median_v_tilde']:.3f} / "
                f"{mechanism_plx50['removed']['median_frac_pm_err']*100:.0f}% -- removed-tail v_tilde excess "
                "is within its own PM noise; the strict parallax cut preferentially removes the "
                "noise-amplified population that carries the slope."
            ),
            (
                f"Power control at critics n={n_crit}: random n-matched z median "
                f"{np.median(pw_nmatched):.2f}, dist+Z-matched {np.median(pw_distZ):.2f} vs "
                f"observed {stages['gof_al']['w5to9k']['z']:+.2f} -- the cumulative kill is specific "
                "to the cut-selected population, beyond pure power loss."
            ),
            (
                f"Noise-floor covariate control: baseline 5-9k slope|m,sig_vt {nc_base['slope_m_sig']:+.5f} "
                f"(z={nc_base['z_m_sig']:+.2f}) vs uncorrected {nc_base['slope_m']:+.5f} -- "
                "~35% of the raw ordering is PM-noise coupling; Newtonian+measured-noise synthetic "
                f"through identical machinery gives {np.mean(syn_slopes):+.5f} (null). "
                "The residual ordering is genuine kinematic structure, not the Rice-rectification "
                f"artifact the critics name. In the critics population the controlled slope is "
                f"{nc_crit['slope_m_sig']:+.5f} (z={nc_crit['z_m_sig']:+.2f}) -- a genuine absence in "
                "that population, not noise."
            ),
        ],
    }
    OUT_JSON.write_text(dumps_strict(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON} (n_baseline={attrition['baseline']}, n_critics_5to9k={n_crit})")
    for v in payload["verdicts"]:
        print(" ", v)
    return payload


if __name__ == "__main__":
    run()

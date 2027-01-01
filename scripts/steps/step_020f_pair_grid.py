#!/usr/bin/env python3
"""Auxiliary run: two-centre pair profile on a finer ambient grid —
extends step_020e (u0 = 0.10, 0.23) with u0 = 0.14, 0.17, 0.20 so the
R_s(u0) / alpha(u0) forward maps used for the empirical ambient profile
u_eff(|Z|) (step_020g) are interpolated, not extrapolated.
"""
import importlib.util
import json
import os
import sys

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
REF_PAIR_PATH = os.path.join(PROJECT_ROOT, "data", "reference", "step_020bef_pair_profiles.json")

U0S = [0.14, 0.17, 0.20]
D_LIST = [0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0]


def load(rel):
    tep = os.environ.get("TEP_EXTERNAL_SOLVER_REPO", "").strip()
    if not tep:
        raise FileNotFoundError(
            "Vendored reference data/reference/step_020bef_pair_profiles.json missing "
            "and TEP_EXTERNAL_SOLVER_REPO is not set."
        )
    prev_dont_write = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec = importlib.util.spec_from_file_location(
            "s59", os.path.join(tep, "scripts", "steps", rel))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        sys.dont_write_bytecode = prev_dont_write


def main():
    if os.path.exists(REF_PAIR_PATH) and not os.environ.get("TEP_EXTERNAL_SOLVER_REPO", "").strip():
        with open(REF_PAIR_PATH, encoding="utf-8") as fh:
            ref = json.load(fh)["grid_u0"]
        if [float(u) for u in ref["u0s"]] == [float(u) for u in U0S]:
            out = {"sector": "two_branch", "u0s": U0S, "rows": ref["rows"]}
            dest = os.path.join(PROJECT_ROOT, "results", "outputs",
                                "020f_pair_profile_grid.json")
            with open(dest, "w", encoding="utf-8") as fh:
                json.dump(out, fh, indent=2)
            print("wrote", dest)
            return

    s59 = load("step_59_two_center.py")
    m = s59.m
    saved = {k: getattr(m, k) for k in
             ("STARVE", "STARVE_LAM", "KPHI_C", "KPHI_PERT",
              "PSI_FROZEN", "PHI0")}
    try:
        ref = {}
        for d in D_LIST:
            rho_AB = s59.src_rho((-d / 2.0, +d / 2.0))
            rho_B = s59.src_rho((+d / 2.0,))
            r_c = max(d / 3.0, 4.0 * s59.SIG)
            psi = s59.solve_linear(rho_AB, 0.0)
            psiB = s59.solve_linear(rho_B, 0.0)
            ref_s = (s59.stress_z_linear(psi, 0.0, d / 2.0, r_c)
                     - s59.stress_z_linear(psiB, 0.0, d / 2.0, r_c))
            ref_d = s59.direct_force(s59.solve_linear(rho_AB, 0.0),
                                     rho_B, 0.0)
            ref[d] = (ref_s, ref_d)
        allrows = {}
        for u0 in U0S:
            rows = []
            for d in D_LIST:
                rho_AB = s59.src_rho((-d / 2.0, +d / 2.0))
                rho_B = s59.src_rho((+d / 2.0,))
                r_c = max(d / 3.0, 4.0 * s59.SIG)
                psi_AB = s59.solve_with(rho_AB, u0, "two_branch")
                F_AB = s59.stress_z(psi_AB, u0, d / 2.0, r_c,
                                    "two_branch")
                psi_B = s59.solve_with(rho_B, u0, "two_branch")
                F_B = s59.stress_z(psi_B, u0, d / 2.0, r_c,
                                   "two_branch")
                F = F_AB - F_B
                Fd = s59.pair_force_direct(d, u0, "two_branch")
                rows.append({
                    "d_over_rstar": d,
                    "y_pair": F / ref[d][0],
                    "y_pair_direct": Fd / ref[d][1]})
                print("u0=%.2f d=%.2f y=%.4f y_dir=%.4f"
                      % (u0, d, rows[-1]["y_pair"],
                         rows[-1]["y_pair_direct"]), flush=True)
            allrows[str(u0)] = rows
    finally:
        for k, v in saved.items():
            setattr(m, k, v)

    out = {"sector": "two_branch", "u0s": U0S, "rows": allrows}
    dest = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "..", "..", "results", "outputs",
                        "020f_pair_profile_grid.json")
    with open(dest, "w") as fh:
        json.dump(out, fh, indent=2)
    print("wrote", dest)


if __name__ == "__main__":
    main()

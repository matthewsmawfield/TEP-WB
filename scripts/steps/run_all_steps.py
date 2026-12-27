#!/usr/bin/env python3
"""
TEP-WB: Full Canonical Pipeline

Executes the complete, rigorously vetted wide binary analysis pipeline sequentially.

Scientific Process:
1. Ingest raw Gaia DR3 catalog (El-Badry 2021).
2. Apply astrometric quality filters (e.g., RUWE < 1.2) to isolate a high-purity wide binary sample.
3. Compute kinematics, integrating metallicity-dependent mass corrections for the high-galactic-latitude sample.
4. Perform statistical fitting of the global kinematic profile to quantify deviations from Newtonian expectations.
5. Generate diagnostic validation plots.
6. Analyze environmental modulation (Disk vs. Halo) to evaluate local potential dependence.
7. Audit final parameters (e.g., universal critical density) for astrophysical validity.
"""

import sys
import subprocess
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
STEPS_DIR = PROJECT_ROOT / "scripts" / "steps"

def print_header(title):
    print("\n" + "="*60)
    print(f" {title}")
    print("="*60 + "\n")

def run_step(script_name):
    print_header(f"Running {script_name}")
    result = subprocess.run([sys.executable, str(STEPS_DIR / script_name)], cwd=str(PROJECT_ROOT))
    if result.returncode != 0:
        print(f"\n[ERROR] Pipeline halted. {script_name} failed.")
        sys.exit(1)

def main():
    steps = [
        "step_000_catalog_ingestion.py",
        "step_001_sample_selection.py",
        "step_002_kinematic_analysis.py",
        "step_003_screening_test.py",
        "step_004_sample_characterization.py",
        "step_005_environment_test.py",
        "step_006_audit_analysis.py",
        "step_007_supplemental_controls.py",
        "step_009_advanced_diagnostics.py",
        "step_010_referee_hardening.py",
        "step_011_mond_comparison.py",
        "step_012_newtonian_forward_model.py",
        "step_008_injection_recovery.py",
        "step_013_claim_consistency_audit.py",
        "step_014_shell_consistency.py",
        "step_015_derived_operator_forward.py",
        "step_016_ambient_saturation.py",
        "step_017_radius_law_estimator_check.py",
        "step_018_environmental_covariate_audit.py",
        "step_019_two_branch_estimator.py",
        "step_020_scalar_shear_ambient.py",
        "step_020b_run_pair_at_derived.py",
        "step_020e_pair_at_strata.py",
        "step_020f_pair_grid.py",
        "step_020c_refined_estimator.py",
        "step_020d_disk_ambient.py",
        "step_020g_ambient_map.py",
        "step_020h_depth_channel.py",
        "step_020i_noise_null.py",
        "step_020j_noise_corrected_ambient.py",
        "step_020k_selection_downturn.py",
        "step_020l_selection_window_inversion.py",
        "step_020l_selection_safe_environment.py",
        "step_020m_eccentricity_mixture.py",
        "step_020n_purity_weighted_profiles.py",
        "step_020o_jacobi_tide_bound.py",
        "step_020p_joint_forward_model.py",
        "step_020q_audit_critics_cuts.py"
    ]
    
    for step in steps:
        run_step(step)
        
    print_header("Pipeline Execution Complete")

if __name__ == "__main__":
    main()

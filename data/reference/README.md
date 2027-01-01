# Reference Embedded Propagator Tables

This directory vendors the pre-solved 2D axisymmetric finite-volume nonlinear elliptic PDE reference tables from Paper 0 (`TEP`, Smawfield 2025a) required by the `TEP-WB` forward-modeling and ambient-inversion scripts (`step_017`, `step_019`, and `step_020` series), ensuring that `TEP-WB` is 100% standalone-reproducible without an adjacent `../TEP` checkout.

## Files and Provenance

1. `step_56_embedded_two_branch.json`
   - **Source:** `TEP/results/step_56_embedded_two_branch.json` (Paper 0, Step 56: 2D axisymmetric finite-volume solve of $\nabla \cdot [\mathcal{P}_{,\xi}(\xi)\,\nabla u_{\rm grav}] \propto \rho$ on the uniform ambient scalar-shear background $u_0$, with $\mathcal{P}_{,\xi}(\xi) = \epsilon_{\rm reg} + k\sqrt{\xi} + 2\xi$, $k = 16.03$, $\epsilon_{\rm reg} = 10^{-4}$, grid $N_s \times N_z = 110 \times 220$ over $[0, 10\,r_*] \times [-10\,r_*, +10\,r_*]$).
   - **Contents:** Orientation-averaged monopole profiles $y_{\rm emb}(r/r_*; u_0)$, axial profiles $y_{\rm emb,\parallel}(z/r_*; u_0)$, and equatorial perpendicular profiles $y_{\rm emb,\perp}(s/r_*; u_0)$ across $u_0 \in \{0.12, 0.15, 0.30, 0.57, 0.721, 1.1\}$ for the `two_branch` and `exp_interp` kinetic sectors, plus the `0.721` `baseline_control` reference.
   - **SHA-256:** `e5f0961aff8ce6b1c69a4b3a83367bf77bec341fa8fd67dfa954a1edc948524d`

2. `step_59_two_center.json`
   - **Source:** `TEP/results/step_59_two_center.json` (Paper 0, Step 59: 2D axisymmetric two-centre mutual-force embedded PDE solves across high-ambient `two_branch` nodes $u_0 > 0.23$, required by `step_020l_selection_window_inversion.py`, `step_020m_eccentricity_mixture.py`, and `step_020p_joint_forward_model.py`).
   - **SHA-256:** `1b9a6fd42e19a01ddca548696cae4803897e2aff98491a2b765f0ee1197e42af`

3. `step_32_embedded_propagator.json`
   - **Source:** `TEP/results/step_32_embedded_propagator.json` (Paper 0, Step 32: unit-term cubic baseline embedded propagator environmental sweep required by `step_017_radius_law_estimator_check.py`).
   - **SHA-256:** `499280410a95f4f4a4d307ccdb2aa6c70789a06f0c20d0616aad09c80902e92b`

4. `step_020_embedded_derived_u0.json`
   - **Source:** Pre-solved 2D axisymmetric embedded monopole profiles evaluated directly at each kinetic sector's self-consistent Solar-circle scalar-shear ambient $u_0$ solving $u_0[\mathcal{P}_{,\xi}(u_0^2/2) + 2\beta_A^2] = g_{\rm obs,\odot}/g_t$ ($R_\odot = 8.2\text{ kpc}$, $v_c = 233\text{ km s}^{-1}$, $g_t = 3.4005 \times 10^{-10}\text{ m s}^{-2}$): $u_0 = 0.162910559$ (`two_branch`), $u_0 = 0.207351905$ (`baseline`), and $u_0 = 0.213415349$ (`exp_interp`).
   - **SHA-256:** `64ed573c6668fe7f505dfb2937ebde2ecc81af3631bd43488407de5b8eff664e`

5. `step_020bef_pair_profiles.json`
   - **Source:** Pre-solved two-centre axisymmetric embedded PDE mutual-force profiles $y_{\rm pair,\parallel}(d/r_*; u_0)$ on the `two_branch` kinetic sector (Paper 0, Step 59 solver evaluated at $u_0 = 0.162910370$ for `step_020b`, $u_0 \in \{0.10, 0.23\}$ for `step_020e`, and $u_0 \in \{0.14, 0.17, 0.20\}$ for `step_020f`).
   - **SHA-256:** `e77e936c8056ab3809c78a09a1c88dfcc37edb0c74f71f5229c29dce9c9f4558`

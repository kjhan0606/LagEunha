# Fable answer (2026-11-30) to Docs/ASTRA_CONSULT5_2026-11-30.md (summary of the agent's report)

Read-only; did not open Astra's reply 5 (saw only its one-line summary in runs/JOBS.txt).

D1. No missing dimensional factor (verified): weight graph K = A(Zi+Zj)/(4d^2) in all three codes (Laguerre face
shift dW/2d); pair viscosity per face without face-count normalisation; chord 2V / sum A|n.n'| valid in any d; the
leave-one-out e/(1-h) is exact Sherman-Morrison except that e uses the limited gradient while M^-1 is unlimited.
Dimension-dependent in effect: d/chord != 1 for space-filling cells (1.33 hexagonal, 1.5 FCC, 1.57 BCC; only the
radial/tangential ratio matters, second order); the held-out floor is exact only in 1D (deficit/closing ~1, 0.75,
0.45-0.6 in 1D/2D/3D; earlier one-sided variants moved the 3D plateau only 47.1 -> 48.7); Jacobi sweeps converge
~1/d per sweep; trace-curvature bias grows with d; geometry (main).

D2. The 3D state (rho 58, u 0.5, |v_r| 0.065) is a valid Rankine-Hugoniot state of a shock ~5 % too far out:
rho2 = 4 rho1(R) = 4 (1+t/R)^(d-1); with R = r_s(1+eps) the local deficit is (d-1) 3/4 eps (0 in 1D, 0.75 eps in 2D,
1.5 eps in 3D). rho = 58 gives eps = 4-6 %; momentum check p2 = 19.5 vs (gamma-1) rho u = 19.3. eps N = 0.16-0.22 h0
(about a fifth of the captured width), same offset in cells as in 2D. No missing momentum term; a thinner captured
shock or more cells per r_s fixes it.

D3. Essentially all of the plateau deficit is resolution: deficit x N = 0.45 / 0.37 / 0.33 at N = r_s/h0 = 1.8 / 2.6 /
3.5 (first order with a startup transient). Prediction: runs/noh3d64_L3 at t=1.0 (N=7) plateau ~61 (60.5-61.5); 58-59
would indicate a real 3D defect. A 2 % plateau needs N ~ 15.

D4. The excess of kappa=1 over Hermite (-d^2/8 u''_nn per face) adds ~ -d^2 lap(theta) to Vdot/V, steepening
compression fronts: helps a blast shell, biases smooth converging flow.
Rank 1 (untested): resolution-blended target: m_i = n.G_i.n, m_j = n.G_j.n, Delta = n.(u_j-u_i)/d,
phi = min(1, |m_i+m_j-2 Delta| / (|m_i-Delta| + |m_j-Delta|)) (0 if the denominator vanishes; unresolved cubic part,
~0.05-0.15 in the Noh pre-shock, 1 across a jump); coefficients (a_j, g_i, g_j) = (1-phi) spline(mode 2) +
phi (1/2, c/2, (c-r)/2); frozen coefficients, same transpose; keep SQUEEZE=3 for pair separation.
Rank 2: spline + SQUEEZE=3 as tested. Rank 3: quadratic face average.
Discriminating experiment: 3D glass Sedov to 0.008 and 3D Noh to 0.5 with rank 1 (pass: Sedov L1 <= ~0.33, Noh
pre-shock <= ~0.035); free pre-check: histogram of phi on existing snapshots.

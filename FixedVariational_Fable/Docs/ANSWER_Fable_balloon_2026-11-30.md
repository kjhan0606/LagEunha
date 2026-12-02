# Fable answer (2026-11-30) to Docs/QUESTION_balloon_noh_gresho_sedov_2026-11-30.md

Read-only agent; read shared_graph.inc (30-45, 100-230), kinetic_transpose.inc, runs/JOBS.txt; did not open 1D/3D; ran nothing.
Statements about test outcomes are inference.

## 1. Diagnosis
kappa multiplies three different things at once. With the face centroid in the frame of i as c = a_i n + t
(n = r/d, t the tangential offset from the pair axis, s = a_i/d), for a linear field with gradient G the target
relative to the bisector is (hand algebra):
- tangential-offset term: t.G.n + kappa n.G.t - only kappa = 1 gives 2 t.S.n, which vanishes for rigid rotation;
  otherwise (1-kappa) t.Omega.n, a spurious weight rate under pure rotation;
- off-centre term: (kappa-1)(s-1/2) d n.G.n - only kappa = 1 is linear-exact when W_i != W_j;
- axial curvature term: kappa (d/4) n.(G_i-G_j).n - second order; kappa = 1 doubles the Hermite value.
Noh pre-shock: locally affine image of a lattice with W ~ 0, faces centred on the pair midpoint (t = 0, s = 1/2): the
whole kappa term is the axial curvature bias; for u = -r_hat it is d^2/8 * 3 cos(a) sin^2(a) / r^2 (oblique pairs),
integrated in time by W_dot ("more sweeps, more error"); d/lbar may amplify it on long oblique pairs (inference).
Gresho has rotation and t != 0 and needs the objective value kappa = 1. Sedov shell has |W_i-W_j|/d^2 up to 1.3, so
s-1/2 = O(1) and kappa < 1 is a first-order error there. Noh asks for a second-order fix, Gresho/Sedov for first-order
exactness; they conflict only because one scalar scales both.

## 2. Candidates (same form: u_f = alpha_i u_i + alpha_j u_j + G_i g_i + G_j g_j; enters shared_graph.inc 204-218,
transpose kinetic_transpose.inc 9-13 / 24-26: force on i force*(alpha_i n - c/d), on j force*(alpha_j n - (r-c)/d),
motion_dual[i][d][k] += force n_d g_i[k]; frozen geometric coefficients keep the energy identity; nil cost)
- Rank 1, A: linear on the axis, full gradient tangentially: alpha_i = 1-s, alpha_j = s, g_i = (1-s) t, g_j = s t.
  Linear-exact for any s, t; objective; axial value bounded by the two generator velocities. Noh ~ kappa = 0 (6.3 %);
  Gresho/Sedov ~ kappa = 1 level. Risk: if Gresho needs the doubled curvature term, Gresho -> 1.6-1.8 %.
- Rank 2, B: cubic Hermite on the axis, full gradient tangentially: alpha_i = h00(s), alpha_j = h01(s),
  g_i = d h10(s) n + h00 t, g_j = d h11(s) n + h01 t (h00 = 2s^3-3s^2+1, h01 = 1-h00, h10 = s^3-2s^2+s,
  h11 = s^3-s^2); linear-exact; = kappa 0.5 at s = 1/2, t = 0. Noh ~ 6.5 %; risk: unlimited gradient
  extrapolation in the shell (Sedov peaks).
- Rank 3, C: B plus the face average (1/2) H_n : Sigma_f; needs a Hessian, two-ring transpose; small expected gain.
- Not recommended: another metric change.

## 3. Discriminating experiment
Diagnostic with separate factors kappa_ax (axial) and kappa_tan (tangential / off-centre), s-dependent coefficients;
Noh, Gresho, Sedov at (0, 1) = A [predict Noh <= 6.5, Gresho ~ 1.55, Sedov ~ 2.1/2.5], (Hermite, 1) = B [same if the
diagnosis holds], (1, 1/2) cross-check [Noh ~ 8.5, Gresho ~ 1.8, Sedov degraded]. Cheaper pre-check: per-face
magnitudes of the three terms in the Noh pre-shock, Gresho ring and Sedov shell from existing snapshots.
Caveat: even at kappa 0-0.5 the Noh pre-shock error (.006-.007) and scatter (1.0-1.1) stay above Riemann
(.0003 / 0.91): probably pair viscosity or metric split, not the target.

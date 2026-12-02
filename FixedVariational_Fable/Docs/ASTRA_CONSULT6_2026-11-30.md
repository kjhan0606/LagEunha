# Astra consultation 6 (2026-11-30, night): no local discriminator separates the Noh pre-shock from the Sedov shell

Read-only; everything inline. Follows consultations 4 and 5 (memos and your replies are in the <stdin> block) and Fable's
answers (Docs/ANSWER_Fable_balloon_2026-11-30.md, Docs/ANSWER_Fable_dimension_2026-11-30.md, also inline).

## What was tested after your reply 5 (2D, 64^2 Noh / 128^2 Gresho / 128^2 Sedov; Riemann 5.83 % / 1.66 % / 3.27, 1.95 %)
| target / separation | Noh | Gresho t=0.6 (t=1.2, 1.8) | Sedov rho / P |
|---|---|---|---|
| default (linear-trace mean, d/lbar) | 8.53 | 1.547 (2.377, 2.991) | 2.06 / 2.51 |
| Hermite spline (TRACE_SPLIT=2) + your repulsion (SQUEEZE=3, unresolved-approach driven) | 6.07 | 1.573 (2.469, 3.205) | 2.64 / 3.02 |
| Fable's blend phi = min(1,|m_i+m_j-2D|/(|m_i-D|+|m_j-D|)) + SQUEEZE=3 | 7.61 | 1.559 | 2.33 / 2.71 |
| blend switched by the face's own pair viscosity (q>0 -> default target) | 8.30 | 1.568 | 2.35 / 2.71 |
| blend with a dimensionless floor eps(|G_i|+|G_j|+cbar/d), eps=0.03 | 7.16 | 1.571 | 2.40 / 2.79 |
| same, eps=0.1 | 6.94 | | 2.45 / 2.84 |
Also: spline + SQUEEZE=2 in 3D: glass Sedov L1 0.467 vs 0.314 (t=0.008); 3D Noh L1 0.055/0.097/0.168 vs 0.090/0.165/0.248, plateau unchanged; 1D suite with spline + repulsion passes but blast 4.03 vs 2.82 %.
phi statistics (final snapshots, approximate Delaunay gradients): Noh pre-shock median 0.13 mean 0.27, Noh shock 0.84,
Sedov shell 0.82, Sedov ambient (gas at rest) 0.82 -> with eps = 0.03 / 0.1: Noh pre-shock 0.09 / 0.05, Noh shock
0.63 / 0.45, Sedov shell 0.45 / 0.28, ambient 0.01 / 0.01. The pair viscosity is active (q>0) on most pre-shock faces
of the cold converging Noh flow.
3D Noh: self-similarity check (64^3 in side 3 at t=0.5 = side 6 at t=1.0 to 4 digits); side-3 run to t=1.0 (N = r_s/h0 = 7)
running; Fable predicts plateau ~61 if first-order resolution.

## Interpretation (mine, to be challenged)
The Noh pre-shock and the Sedov shell are both resolved, smooth compressions for any local velocity measure; the
default target's doubled curvature term (Fable: ~ -d^2 lap(theta) in Vdot/V) steepens compression fronts, which the Sedov
shell needs and the cold converging inflow does not. The physical difference is thermodynamic (cold vs hot gas, Mach
number of the compression), which a local switch would turn into a cold-inflow special case.

## Questions
E1. Is the steepening benefit of kappa = 1 in Sedov / Gresho genuine accuracy, or compensation for something else
    (e.g. a too-diffusive pair viscosity or the slip response), so that the right fix is elsewhere and the target can
    be the Hermite / affine-exact one everywhere? What would show it?
E2. If it is compensation: which ingredient (pair viscosity strength / its leave-one-out detector with the limited
    gradient, the d/lbar metric, the 8 sweeps) should carry the steepening, physically justified and identical in
    1D/2D/3D? Concrete formula, transpose, cost.
E3. If a discriminator is unavoidable, is a Mach-number-based one (compression speed against sound speed, a
    dimensionless universal constant) physically defensible, or is it a test-specific patch in disguise?
E4. Single most discriminating experiment.

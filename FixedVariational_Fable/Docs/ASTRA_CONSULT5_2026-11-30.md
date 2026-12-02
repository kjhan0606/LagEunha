# Astra consultation 5 (2026-11-30, evening): is the Noh deficit a problem of DIMENSION?

The project lead suspects that the Noh failure of the dynamic variational operator is a dimensional problem, since it
is fine in 1D and degrades in 2D and further in 3D. Read-only consultation: do not edit, do not run. Everything is in
the <stdin> block: this memo, the earlier consultation 4 (memo + your reply), source excerpts of the pair viscosity and
of the weight target in 1D / 2D / 3D, and the laboratory log of today.

## Facts (all with the adopted default unless noted; Riemann-operator values in brackets)
Noh: cold gas (P0 = 1e-6, gamma = 5/3), unit inflow speed toward the centre; exact post-shock density 4, 16, 64 in
1D (wall), 2D (cylindrical), 3D (spherical); pre-shock density (1 + t/r)^(d-1); shock speed 1/3.

| | 1D (200 cells, wall) | 2D (64^2 in a box, 2608 evolved cells) | 3D (64^3, box side 6) |
|---|---|---|---|
| density L1 | 0.53 % [0.40] | 8.53 % [5.83] (r<0.36, t=0.6) | 0.090 / 0.165 / 0.248 at t=.5/.75/1 |
| plateau / post-shock mean | ~exact | 15.29 [15.50] of 16; rms scatter 1.35 [0.91] | 48.0 / 55.1 / 57.9 of 64 [HLLC moving mesh 68.5 at 0.5] |
| pre-shock error | small | L1 0.0115 [0.0003] | L1 0.055 / 0.076 / 0.073 |

Today's findings:
1. Pre-shock (upstream) error: the kinematic target of the weight rates (mean of two LINEAR traces at the face
   centroid) doubles the curvature term d^2/8 u'' of the midpoint value; in converging flow this biases the face
   speeds by ~(h/r)^2. A cubic-Hermite spline target (affine-exact, full tangential gradient; with head-on repulsion
   to keep pairs apart) halves the upstream error in 2D AND 3D: 2D Noh 6.11 %, scatter 0.97; 3D L1 0.055 / 0.097 /
   0.168, pre-shock 0.031 / 0.039 / 0.043. But it costs Gresho late (3.29 vs 2.99 % at t=1.8), 2D Sedov pressure
   (3.02 vs 2.51 %), 3D Sedov (0.467 vs 0.314), 1D blast (4.03 vs 2.82 %): the doubled curvature term also kept
   approaching pairs apart; without repulsion the spline target lets pairs collapse (Gresho t=0.94, 1D blast).
2. 3D plateau: UNCHANGED by the spline target (47.7 / 54.2 / 56.9). Mass-weighted profile at t=1.0 (adopted):
   pre-shock gas NOT heated (median specific u 5e-6 vs IC 1.5e-6); cells at 0.5-0.9 r_s have the correct specific
   energy u = 0.48-0.50 (exact 0.5) but density 57.5-59 (exact 64), mean |v_r| 0.065 behind the shock; wall-heating
   core r < 0.4 r_s (u 0.65-1.9, rho 15-41); the shock is spread over 0.9-1.2 r_s. At t=0.5 the shocked sphere is
   r_s = 0.167 = 1.8 cells of h = 6/64 = 0.094; at t=1.0, 3.5 cells. 2D Noh at t=0.6 has r_s = 0.2 = 6.4 cells of
   h = 1/32 (same pattern, smaller deficit).
3. 1D has an exact per-edge weight fit, no d/lbar factor, no tangential direction, no convergence (planar), and the
   upstream flow is uniform.

## Questions
D1. Is the Noh deficit a dimensional problem, and which dimension-dependent ingredient is responsible: (a) the
    geometric convergence (div u = -(d-1)/r, pre-shock compression ~(1+t/r)^(d-1)) interacting with the linear
    reconstruction (trace target, pair viscosity's leave-one-out fits), (b) the number of neighbours / faces per
    cell and the d-dependent normalisation of the pair viscosity, impedances, chords (lbar = 2V / sum A|n.n'|),
    the weight-rate graph (D^T M D) or its 8 Jacobi sweeps, (c) the shock-capturing of a converging shock in d
    dimensions (shock thickness in cells vs r_s in cells; post-shock velocity not zero), (d) something else?
    Check dimensional consistency of the formulas in the excerpts (factors of 2 that are 1D-exact but not d-D,
    sums over faces normalised by face count, volume vs length scales h = V^(1/d)).
D2. Why would cells with the CORRECT post-shock specific energy (0.5) have density 58 instead of 64 in 3D while the
    gas is not at rest (|v_r| ~ 0.065)? What does this imply for the momentum / pressure balance of the converging
    shock in the variational operator, and which term would fix it physically in every dimension?
D3. How much of the 3D plateau deficit is plain resolution (r_s = 2-3.5 cells), and what is the cheapest test that
    separates resolution from a dimensional defect (e.g. 64^3 in a box of side 3 instead of 6, or 32^3 vs 64^3, or
    the 2D cylindrical problem at matched cells per r_s)?
D4. Given the trade-off of finding 1 (the curvature term of the target doubles as pair separation), propose ONE
    dimension-consistent rule that gives an accurate target in converging flow AND keeps pairs apart, physically
    justified, local, exact energy (state the transpose), 50-100 us per cell and step. Rank candidates and name the
    discriminating experiment.

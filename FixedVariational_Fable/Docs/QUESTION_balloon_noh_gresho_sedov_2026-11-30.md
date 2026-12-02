# Question (2026-11-30): separating the Noh / Gresho / Sedov trade-off in the dynamic variational weight rule

Asked at the same time to Astra and to a Fable agent at the user's request. Please answer independently and
read-only (do not edit code, do not start runs, do not cancel jobs). Reply with a proposal, its physical
justification, and how it would be tested.

## Context
Tree (read access): /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1 (log: runs/JOBS.txt, last ~150 lines;
manuscript: Manuscript/overleaf_20261129/main.tex, section on the weight rates around eq:var_weight_fit and
eq:var_weight_split, and the 2D Noh section sec:noh2d).

Dynamic variational operator on a Lagrangian Laguerre (power) mesh. The weight rates W_dot minimise

    sum_f M_f ( w_f - ubar_f - A_f J_f / M_f )^2 ,   M_f = A_f (Z_i + Z_j) d_f / lbar_f      (kinematic fit)

and the pressure-jump part uses M_S = A_f (Z_i + Z_j) (metric split, eq:var_weight_split); 8 damped Jacobi sweeps;
pair viscosity; local ticks; the same rule in 1D/2D/3D (1D has no factor d/lbar).
The target ubar_f is the mean of the two one-sided LINEAR velocity traces at the face centroid
(2D: src2d/lib2d/src/shared_graph.inc, lines ~200-220, transpose in kinetic_transpose.inc;
1D: src1d/src/fraction.inc, ~line 159; 3D: src_amg/*.inc).

## The trade-off ("balloon effect")
2D Noh (64^2, t=0.6, density L1 for r<0.36; Riemann operator 5.83 %), Gresho (128^2, velocity L1 at t=0.6;
Riemann 1.66 %), 2D Sedov (128^2 glass, radial rho / P L1; Riemann 3.27 / 1.95 %):

| variant                                              | Noh %  | Gresho t=0.6 % | Sedov rho / P % |
|------------------------------------------------------|--------|----------------|-----------------|
| adopted (factor d/lbar, kappa = 1)                   | 8.53   | 1.55           | 2.06 / 2.51     |
| no factor d/lbar                                     | 7.34   | 2.19           | 2.11 / 2.54     |
| factor only where < 1 (soften close pairs)           | 7.46   | 2.06           |                 |
| factor only where > 1 (stiffen far pairs)            | 8.11   | 1.65           |                 |
| impedance-weighted contact speed + head-on repulsion | 7.61   | 1.55 (t=3: 5.07 vs 4.62) | 2.07 / 2.43 |
| kappa = 0.5 (gradient terms of the target halved = cubic Hermite midpoint value) | 6.51 | 1.77 | 2.77 / 3.04 |
| kappa = 0 (mean of the generator velocities)         | 6.32   | 2.35           |                 |
| kappa = 1.5                                          |        | 1.63           |                 |

Further facts:
- In Noh, more Jacobi sweeps make the pre-shock density error LARGER (2 sweeps 0.0064, 8 sweeps 0.0115,
  32 sweeps 0.0186): the exact fit itself distorts the volumes of the cold converging gas (pre-shock error
  ~ (h/r)^2 ~ 2 %); cells with fixed weights have 0.1-0.3 % there.
- The mean of the linear traces doubles the curvature term d^2/8 u'' of the true midpoint value.
- Gresho has an optimum near kappa = 1 (not monotone in kappa, so not pure damping).
- With the metric split off, Noh gives 6.83 %, but the 2D Riemann problem (Lax-Liu 3) stalls.

## Question
How can the behaviour that Noh wants (kappa towards 0..0.5, no stiffening of far pairs) be separated from what
Gresho and Sedov want (kappa ~ 1, stiffening), in ONE rule that is physically justified, the same in 1D/2D/3D,
without test-specific switches or tuned constants, conserving energy exactly (every change of the target needs its
exact transpose), local (no global solve), and at 50-100 microseconds per cell and step?

For example: what physical quantity distinguishes the cold converging pre-shock flow from the vortex and from the
blast shell, and is there a formulation (quadratic reconstruction, face average instead of the centroid value, a
volume-consistent target, a different metric, splitting the compressive and the shear part of the target, ...)
whose consequence is the right behaviour in all three tests without a switch?

Please be concrete (formula, where it enters, the transpose), rank your candidates, and name the single experiment
that would discriminate between them.

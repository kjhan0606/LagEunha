# Ownership constraint under the metric split: energy identity (derivation only)

2026-12-06, after the failure of the Re 20 cylinder at t = 10.77 (six generators of the front stagnation zone
converge on one wall point 1-2.6 h away from their own cells; `runs/JOBS.txt`, `figs/cylfail/`).
No code was changed for this note. The local ownership constraint of 2026-11-27 (`GFS_VAR_OWNERSHIP_LOCAL`)
exists, but it was written before the metric split (adopted 2026-11-30) and its energy accounting does not hold
with it: on the cylinder restart the first evaluation fails the power identity (power -0.0238), with
`GFS_VAR_METRIC_SPLIT=0` the same switch closes to -3e-15.

## 1. The closure as it is (metric split, local sweeps)

For every cell i: weight W_i, weight rate w_i. Per evaluation the operator builds

- the kinematic load t (`trace`): the weight rates that make the faces follow the fluid, t = T v;
- the pressure-jump load l (`drive - trace`);
- the fit metric K (graph `g`) and the slip graph S (`g2`, the face impedances without the d/chord factor);
- B_K, B_S: the m-sweep approximate inverses (`local_slip`), symmetric and positive.

Rates and what carries their power:

    kin = B_K t                      kinematic part
    b   = B_S l                      slip
    w   = kin + b                    weight rate

    l.w = (B_K l).t + l.B_S l

The first term is the work of the reaction on the generators (the transpose of t = T v with `peff = B_K l`,
`kinetic_trace_transpose`); the second is heat, non-negative by the decomposition of the sweeps. This is the
power identity of the weight sector that the evaluation checks.

## 2. The constraint

For a pair of neighbours (i, j) at distance d, sigma = (W_i - W_j)/d^2. The face lies between the two generators
when |sigma| <= 1. Ownership with a factor k: |sigma| <= k. For an edge at the limit, with s = sign(sigma),

    nu = s (w_i - w_j) - k d(d^2)/dt  <= 0,        d(d^2)/dt = 2 r.(v_j - v_i)     (r from i to j)

(k = 1 in the code of 2026-11-27, which also uses |sigma| >= 1 as "at the limit").
A multiplier lambda >= 0 per such edge enters as a load: l' = l - A^T lambda, with (A x)_edge = s (x_i - x_j),
and the two generators receive the reaction -/+ 2 k lambda r (they are pushed apart; equal and opposite).

## 3. Energy identity with multipliers under the metric split

Rates with the constraint: w = kin + b', b' = B_S l', l' = l - A^T lambda, kin = B_K t as before.

    l.w = l.kin + l.b'
    l.kin = l'.kin + lambda.(A kin) = (B_K l').t + lambda.(A kin)          (B_K symmetric)
    l.b'  = l'.b'  + lambda.(A b')
    A kin + A b' = A w = nu_res + k d(d^2)/dt                               (definition of the residual)

    l.w = (B_K l').t  +  l'.B_S l'  +  lambda.(k d(d^2)/dt)  +  lambda.nu_res

- (B_K l').t : reaction through the kinematic transpose, with `peff = B_K l'` (the K-slip of the FINAL load);
- l'.B_S l' : slip heat of the S graph for the final load (>= 0);
- lambda k d(d^2)/dt : work of the pair reaction -/+ 2 k lambda r;
- lambda nu_res : heat, nu_res = the part of the violation that is left with the FINAL rates kin + B_S l';
  non-negative when no edge is over-corrected.

The identity holds for any lambda >= 0; the constraint only decides how large lambda is.

## 4. What the present code does, and the defect

`shared_constrained` (K stage) determines lambda with the K-slip rates kin + B_K l', books the heat
lambda nu_res^K into a scratch array, and leaves l' in `g->load`. The metric-split stage then computes
b' = B_S l', deposits only l'.B_S l', and overwrites the scratch array. The pair reaction (fraction.inc) and the
transpose with `peff = B_K l'` are applied. Compared with section 3 one term is missing:

    defect of the power identity = - lambda . nu_res^S,     nu_res^S = A (kin + B_S l') - k d(d^2)/dt

i.e. the heat of the residual violation evaluated with the rates that are actually used. It is not small: the
multipliers were tuned for the K response, the S response of the same load is different (that is the point of the
metric split), so nu_res^S is neither zero nor of one sign. This is the -0.0238 of the cylinder restart.
The equality (measured defect = - lambda . nu_res^S) is a prediction of this derivation; it has not been checked
numerically yet and is the first thing to verify when the implementation starts.
On the periodic KH test the switch is harmless only because its last safeguard drops ALL multipliers when one edge
stays over-corrected after three fixes (8835 candidate edges, 0 kept).

## 5. What a consistent implementation needs (not done; for approval)

1. Multipliers determined at the S stage: residual nu_res with kin + B_S l', the Uzawa step with the S
   conductance of the edge; each pass = one set of S sweeps.
2. After the last pass one more set of K sweeps for the final load: `peff = B_K l'` for the transpose.
3. Heat lambda nu_res^S deposited (shared between the two cells by impedance, as now), and kept out of the
   sweep identity l'.B_S l' = sum of the sweep heats + exterior share.
4. Over-corrected edges handled edge by edge (halve, then drop that edge), not by dropping every multiplier.
5. One number k for "at the limit" and for the constraint, the same in 1D, 2D and 3D; the scan
   `GFS_VAR_OWNERSHIP_SCALE` (certification of a restart state) with the same k.
6. Under the rank exchange the sums of step 3 over the own cells of all ranks (as the closure sums of v232).
Cost: (passes + 1) extra sets of sweeps only in evaluations that have an edge at the limit.

## 6. How far outside are the faces today (measured)

Share of neighbour pairs with |W_i - W_j|/d^2 above a threshold (Delaunay neighbours, adopted default):

| state | > 1 | > 2 | > 4 | > 10 | > 30 | > 100 | largest |
|---|---|---|---|---|---|---|---|
| cylinder Re 20, t = 10.75 (r < 3) | 1.61 % | 0.48 % | 0.148 % | 0.044 % | 0.012 % | 7 pairs | 3560 |
| KH 256x512 Re 1e5, t = 7.5 | 4.53 % | 0.96 % | 0.136 % | 0.006 % | 0.0005 % | 0 | 41 |
| Gresho, t = 3 | 2.36 % | 0.43 % | 0.041 % | 0 | 0 | 0 | 7.5 |
| Sedov 2D, t = 0.1 | 0.02 % | 0 | 0 | 0 | 0 | 0 | 1.6 |
| Kepler, t = 62.8 | 0.03 % | 0.01 % | 0.006 % | 0 | 0 | 0 | 24 |

The pairs above 100 are the six stagnation generators (200-3500, d/h below 0.01). With k = 1 the constraint would act
on 2-5 % of the pairs of Gresho and KH (the known cost: the Gresho error rose when the bound was on, 2026-11-26);
with k of order 10 it would act on no pair of Gresho and Sedov, 0.006 % of KH, and on the runaway of the cylinder.
k is then a number the user has to choose (as the factor of 2026-11-26), not something the derivation fixes.

## 7. Limits of the constraint

- It bounds the growth of |sigma| at the limit; a state that is already far beyond (the cylinder at t = 10.5:
  sigma up to 430) is frozen, not repaired. Whether the six generators still gather when the bound holds from the
  start needs a run from t = 0.
- It does not remove the cause of the drift itself (a generator carries the momentum of its cell and moves with
  the cell's mean velocity towards the no-slip wall); it turns the unbounded offset between generator and cell
  into a contact force between generators, with its heat.
- Running tests (Slurm 491707-491709, restart at t = 10.5 with v232): ownership + no metric split, no metric split
  alone (control), elastic wall contact.

## 8. Outcome (2026-12-07): implemented, tested, withdrawn

The constraint of section 5 was implemented as `GFS_VAR_OWNERSHIP_BOUND=k` (1D p39, 2D v233, 3D cd75a; default off).
The power identity of section 3 closed to round-off (cylinder restart: -3e-15).

- Cylinder Re 20 from t = 0 with k = 10 (`runs/own_test/b10_t0`): up to t = 6 the bound holds (largest |dW|/d^2 of
  pairs closer than 0.3 h: 10.2 against 173 without it; no pair closer than 0.03 h against 2), no entropy loss.
- KH 128x256 with k = 10: two pairs of cells lose 55-66 % of their entropy function, each in one event (density maximum
  3.4 against 2.1). Diagnosis (`runs/own_test/khdiag`, build v234 with a print): the multiplier of ONE edge (d/h 0.13,
  sigma at -10, approaching pair) runs away within three evaluations, lambda -0.03 -> -84 -> -546 -> -2297, reaction
  power -0.05 -> -0.40 -> +29.7 against a cell thermal energy of 8.8e-4; then "predicted thermal energy not positive",
  retries, and the step is accepted with the thermal energy moved into the kinetic energy of the pair. Energy stays
  exact. The reaction force 2 k lambda r (1.7 at lambda = 84) exceeds the pressure force on a cell (~0.08) by more
  than an order of magnitude: a stiff force that the explicit ticks do not integrate.
- Elastic wall contact (restart at t = 10.5): fails at t = 10.70, earlier than the default (10.77).

A cure (step bound from the reaction, implicit multipliers, or a bound on the weight rates only) would be one more
mechanism. Decision of the user, 2026-12-07: the subsonic Re 20 cylinder is given up (it has no dynamic-Riemann
counterpart; the Mach-3 cylinder stays in the suite) and the bound is removed from the sources. Sources are back at
p38 / v232 / cd74a (2D build v235 identical to v221 on nine families + the Re 20 restart, `runs/id235`); the bound
versions are kept as `*.p39`, `*.v234`, `*.cd75`.

KNOWN LIMIT: with strictly Lagrangian generators and no ownership bound, a stagnation zone on a no-slip wall
collects generators away from their cells; the Re 20 cylinder fails at t = 10.77 (section "cause", runs/JOBS.txt).

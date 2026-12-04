# Review of the stuck-pair direction (consultation 7) — Fable, 2026-12-04

Read-only review. No simulation was run and no file other than this one was written.
Labels: **[V-src]** verified in the source, **[V-log]** verified in existing run logs, **[V-calc]** verified by a
small calculation (toy ODE, `scipy`, scratch directory), **[I]** inference.

## 0. Finding that precedes Q1-Q6: the cylinder runs did not run the adopted default

**Every cylinder run of 2026-12-04 (the failed run, `sym`, `asym` and all spring runs) ran without the head-on
repulsion `GFS_VAR_AV_SQUEEZE=2` and without `GFS_VAR_HEAT_EXACT=1`.**

* [V-src] The adopted defaults are installed by `setenv(...,0)` in `gfs_var_adopted_defaults()`, called only at the
  top of `gfs_variational_pressure_native()` (`src2d/host/Exam/NativeU64/gfs_variational_pressure_native.inc:573-588`).
* [V-src] The library reads each switch once into a function-static (`vp_av_squeeze()`, `original_wall.inc:145`;
  `vp_heat_exact()`, `shared_graph.inc:89`).
* [V-src] The cylinder driver evaluates a full operator in the restart refresh before the stepper is entered
  (`host/Exam/Cylinder/material_boundary.inc:291` -> `gfs_vp_cylinder_refresh`). The switches are therefore cached
  from the raw environment.
* [V-log] `runs/subcyl_pairtest/sym/environment.json` (and `runs/subcyl_env_solid.json`) contain neither variable;
  they list the pre-12-02 switch set explicitly.
* [V-log] The line `[squeeze] faces with excess ...` is printed on call 0 and every 4000 calls whenever squeeze 2 or 3
  is on (`face_response.inc:814`). It occurs **0 times** in `subcyl800_m03/to_t4/log` and in `subcyl_pairtest/{sym,asym,th1e-3}/log`.
  `[weight local]`, which has the same cadence, occurs twice in the 7471 evaluations of `sym`.
* [V-log] Control: `runs/sq_cyl_t*/log` (switch set explicitly on 12-03) do print the line (61735-81115 faces with
  excess), and so does the Gresho default log (`ad_gresho_t.6/log`), where the first operator call is inside the stepper.

Consequences:

1. The reported abort (heat identity off by 1e-9 ... 4e-9 against a 1e-9 tolerance) is the failure that
   `GFS_VAR_HEAT_EXACT` (tolerance 1e-6) was adopted to remove on 12-02. It was off.
2. The statement in 2.3, "a free pair ... would be stopped by the present repulsion", was never tested on the
   cylinder: the present repulsion was absent. Only the ordinary pair viscosity `q(delta)` acted.
3. The "no spring" baseline 24 / 2 / 2 and all mode 0-3 comparisons are relative to a non-default operator.
4. [V-log] In KH 256 (also subsonic shear) squeeze 2 does what it was adopted for: at t=2, pairs below 0.01h 0
   (default 5-12), below 0.05h 7 (61), minimum d/h 0.016 (0.0036) (`JOBS.txt` 2026-12-03 13:47).

So the direction question has to be re-asked after the baseline is repeated with the default really in force (section Q6).
Separately, the defaults should be installed before any operator call in the cylinder path; that order dependence
is a latent bug for every later default.

## Q1. Is the approach strain-driven, and can a speed-dependent force not stop it?

**Partly right, and the conclusion drawn from it is wrong.**

* Strain-driven approach is plausible [I]. The cylinder centre is (2.5, 2), R = 0.5 [V-log], so the pair at
  (3.10, 1.90) sits 4 cells off the rear stagnation point, where the return flow compresses along the wall normal.
  u/d ~ 4 is of the order U/R = 2. Two tracers on the stable manifold of a stagnation point close as exp(-st) with
  no force acting between them.
* "Never separates" is not evidence of binding [I]. In a steady recirculation, tracer separation grows only
  algebraically; leaving d/h = 0.001 at rate s takes ln(1000)/s ~ 1-2 time units. The measured relative speed
  0.005 at d = 2.5e-5 ... 1e-3 gives u/d = 5-200, far above any strain rate, so it is the fast pair mode, not strain.
* **A speed-dependent force with a coefficient proportional to l/d does stop an exponential approach** [V-calc].
  The linear part of the squeeze excess gives du/dt = -c u (1/d - 1/l) for equal cells (free pair closing at 0.08
  from d = 0.74 l: stopped at 0.92 d0). Against a strain drive the balance c u/d = s^2 d gives u = s^2 d^2/c, i.e.
  d' = -s^2 d^2/c: algebraic, not exponential.

  Toy model d'' = s^2 d - nu (d' + s d) + repulsion, s = 4, c = 3.33, l = 0.025, start d = 0.74 l; nu is the
  unknown rate at which the surrounding flow drags the pair back onto the tracer path:

  | law (driven by the raw closing speed) | nu = 0 | nu = 3 s | nu = c/l |
  |---|---|---|---|
  | none | 4.5e-6 | 4.5e-6 | 4.5e-6 |
  | linear excess (in squeeze 2) | 0.69 | 0.36 | 0.077 |
  | full squeeze-2 excess `q(F u) - q(u)` | 0.69 | 0.36 | 0.077 |
  | Hugoniot part only, factor (l/d)^2 | 0.40 | 0.011 | 0.0012 |
  | route A, n = 1, k = 1 | 0.50 | 0.016 | 0.0017 |
  | route A, n = 2, k = 1 | 0.54 | 0.062 | 0.018 |

  (minimum d/l within 3 time units.) What cannot be had from a damping force is a restoring part: it prevents
  collapse, it does not separate.
* What actually failed at low Mach number [V-src]: (a) on the cylinder, the repulsion was off (section 0);
  (b) in general, the repulsion is not driven by the closing speed but by `active` (`original_wall.inc`,
  `ds=active`), the viscosity's own limited delta = min(closing, max(reconstructed, fraction x held-out deficit)).
  For an approach that the fitted gradients explain, delta -> 0 and with it viscosity and repulsion. Squeeze 3
  (`closing - c_resolved`) is zero by construction for affine motion. Whether `active` is close to `closing` for
  d << h is open: `reconstructed` is evaluated at the face centroid, ~h from a near-coincident pair, so gradient
  noise times h may saturate it [I]. `GFS_VAR_AV_DIAG` prints exactly these quantities.

## Q2. Ranking of routes

| rank | route | energy | 1D/2D/3D | shocks | shear | verdict |
|---|---|---|---|---|---|---|
| 1 | **S: the adopted squeeze 2, actually switched on** (then, only if the diagnostic demands it, its driver) | exact; partner = pairwise viscous heat, non-negative, already in the ledger | already one rule | regressions done 12-03; F = 1 where l = d | KH: neutral to slightly better; Gresho regression done | repeat the test first |
| 2 | **D: remove the d/c bound of surviving pairs** | exact (Q5) | pair-local | coupled bound never active in Noh [V-log 12-03] | must not touch the resolved flow | needed anyway; open premise |
| 3 | A: new quadratic law | exact (viscous heat) | yes | same as S | negligible | redundant with S |
| 4 | C / E: centroid spring | exact in total, non-potential | 2D only so far | untested | fails Gresho at the strength the cylinder needs | drop |
| 5 | B: relocation | not exact (+0.106 % in 99 steps) | - | - | - | drop |

Reasons:

* **S before anything new.** It is the adopted, regression-tested, parameter-free law. It contains both the linear
  and the Hugoniot term with the factor l/d, it is locally implicit, and it gave a floor near 0.015 h in KH. It has
  not been tested on this problem.
* **D is complementary, not an alternative.** Even with S, KH keeps 7-14 pairs below 0.05 h and 4-8 ticks. Mixing
  drives tracers towards Poisson statistics (fraction of cells with a neighbour inside eps h ~ pi eps^2 in 2D,
  i.e. d_min ~ h/sqrt(N)) [I], so some close pairs always exist and their cost must not scale as h/d.
  [V-src] With the adopted switches the only bound proportional to d/c is the coupled one
  (`vp_coupled_om2 + hs_jump`): the acoustic `d/(c_i+c_j)` bound is inside `if(!hess)`, the viscosity bound uses
  `min(1, sqrt(V)/d)` with `GFS_VAR_AV_BOUND_IMPEDANCE=1`, the repulsion is implicit. The kinematic bound d/|dv| at
  the observed 0.005 is ~h/c, harmless.
* **A adds nothing to S** (Q4).
* **C** needs a constant, has no physical energy partner, and its force is bounded by k h as d -> 0, so it is weak
  exactly where it is needed (mode 3: d/h = 0.0004 at t = 2.81). E only spreads the drain (Q3).

## Q3. The spring: why the work is one-signed

Identity [V-src for the accounting, I for the application]: the block applies F = -k_i d_x|s_i|^2 and books
`mh[i] = k_i d_x|s_i|^2 . v` against the thermal energy of cell i. Hence

    integral F.v dt = -k [ Delta|s|^2 - integral (d|s|^2/dt)_other dt ],

where "other" is every way the offset changes that the force does not see: the weights (c depends on W), wall and
mirror faces (skipped), and the variation of k itself.

* In a statistically steady shear layer Delta|s|^2 is bounded, so **sustained one-signed work exists if and only if
  the undifferentiated channels have a mean rate**. A force that is the complete gradient of a state function
  cannot do sustained work in a stationary state. The missing derivative of c(W) (and of k for modes 2-3, where k
  correlates with the shear that makes the offset) is therefore the necessary cause. Which of the two dominates
  was not measured.
* The observed sign (U drains) means the generators persistently move along the spring force, while the faces,
  which follow the gas through the weight closure, re-create the offset. It is a heat pump: thermal energy of one
  cell -> jitter -> pair viscosity -> heat in other cells.
* Pairwise accounting (E) changes where the heat is taken, not its sign or mean. It dilutes the drain.
* The honest form is a stored potential: E = K + U + sum e_i(x, W) with k_i a constant of the cell and the force
  -(d_x + J^T d_W) e through the same closure transpose that the pressure uses. No new state variable is needed,
  because e is a function of the geometry; the ledger gains the term sum e_i. But a constant k_i needs a rate. The
  only state-free candidates are c/l (mode 0, which already raises the Gresho error from 1.55 to 1.98 % at
  beta0 = 1e-3) or a tuned number. I see no parameter-free, physically justified k. **Recommendation: stop C.**

## Q4. Route A

* [V-src] `vp_pair_q` gives, for equal cells, q(delta) = rho delta [sqrt(c^2 + b^2) + b]/2 with b = (gamma+1) delta/8.
  Squeeze 2 applies q(F delta) - q(delta), F = max(1, l/d):
  excess ~ rho c delta (F-1)/2 + rho (gamma+1) delta^2 (F^2-1)/8.
  **Route A with n = 2 and the Hugoniot constant is the second term, already in the code**, including its
  transpose (equal and opposite forces, heat = pressure x area x closing speed, impedance split).
* Ratio of the two terms = 4c / ((gamma+1) delta (F+1)). The quadratic term matters only when F delta > ~1.7 c.
  For a strain-driven pair F delta = s l ~ 0.1 = 0.03 c. A quadratic-only law is the weaker 3 % of what exists.
* Does it hold a pair at d* ~ l? [V-calc, table in Q1] Only if the pair is inertially free (nu = 0). If the flow
  drags the pair (nu >= a few s), A slows the collapse to an algebraic one and reaches 0.01-0.06 l within 3 time
  units; the linear term holds 0.08-0.36 l in the same model. "d* = k^(1/n) l independent of s and c" is the
  nu = 0 result only.
* Planar shocks: F = 1 for a pair that fills its cells, so nothing changes on a lattice. On a glass l/d scatters
  around 1 and pairs with d < l get (l/d)^2 on the Hugoniot term. That is already what squeeze 2 does, and the
  Noh/Sedov regressions of 12-03 cover it.
* Smooth strain: only non-affine pairs (d < l) feel it. The quadratic stress rho (s l)^2 is of truncation order;
  the linear one, rho c s l (l/d - 1), is a first-order shear viscosity nu ~ c l on those pairs if it is driven by
  the raw closing speed. That is why the driver is `active`, and it is the real design question: **not linear
  versus quadratic, but which closing speed drives the repulsion.** A raw-closing driver must be paid for in
  Gresho and Kepler and should be considered only if the diagnostic shows `active << closing` during the approach.

## Q5. Route D: what is stiff, and can it be implicit and exact?

* What is stiff [V-src plan + excerpt, I]: the map from the pair's relative position to its common face has gain
  (offset of the face centroid)/d: a relative displacement delta across the lever swings the face by
  A (o/d) delta, exchanging volume between the two cells at constant V_i + V_j; the pressures answer with
  Gamma = gamma P/V. omega ~ c A/(V d) follows. The stiffness is the part (1 - phi) that the weight closure does not
  absorb: with a face that follows the gas exactly it is zero. It is a conditioning residual of the closure, not
  resolved physics. Second contribution: the pressure-jump term `hs_jump`, also proportional to 1/d.
  `GFS_VAR_BOUND_AUDIT` prints "levers" against "jump"; which one sets the bound for the cylinder pair is not known.
* Energy-exact implicit update: yes in principle. The mode is one scalar per pair (exchange volume) with
  equal and opposite impulses. Momentum is exact by construction. Energy is exact if the pressure in the update is
  the discrete gradient -(U(V1) - U(V0))/(V1 - V0) of each cell's adiabat (a scalar Newton solve per pair, local);
  or, more simply, by depositing the remainder in the two cells as the present ledger does. The partner is the
  P dV exchange of the two cells; the discrete-gradient form is reversible.
* **Caveat that the memo omits** [V-log, `JOBS.txt` 2026-12-03 08:23]: the premise check of the pair-mode plan
  already failed: "the linear pair-oscillator model does not hold (measured coupling 1/5 of the Gershgorin entry;
  heating with the bound removed occurs at omega H ~ 0.8 ... a nonlinear effect, not the linear instability)".
  So D as "exact rotation of a linear oscillator" is not supported by the project's own measurement. Two
  parameter-free forms remain: (i) a sharp bound instead of the Gershgorin row bound (a factor ~5 on every close
  pair, no new physics); (ii) removing the residual at its source, an exact pair-local closure of the weight
  difference for the dominant face, so that its mean normal velocity equals the gas velocity. `GFS_VAR_PAIR_BLOCK=1`
  already relaxes dominant pairs as 2x2 blocks (173 at the restart [V-log]); why the coupled bound still scales as
  d/c after that block is the question D has to answer first.
* It cannot be the whole solution: conditioning in d (the 1e-9 identity, the geometry guards) remains, so a lower
  bound on d from S is still needed.

## Q6. The single most discriminating experiment

**Repeat the restart t = 2.48 -> 3.2 with `GFS_VAR_AV_SQUEEZE=2` and `GFS_VAR_HEAT_EXACT=1` set explicitly in the
environment JSON** (same build v176b, `GFS_VAR_BLOCK_SOLID=1`), with `GFS_VAR_AV_DIAG` (or the pair observer) on
the pair 63270/63278 and `GFS_VAR_BOUND_AUDIT` for the bound. Check that the log contains the `[squeeze]` line.
Record the counts below 0.1 / 0.03 / 0.01 h, the minimum tick, and for the pair: closing, `reconstructed`,
`fraction`, `active`, F, the implicit factor.

* Counts 0 below 0.03 h, pair held near 0.01-0.1 h, no abort: the cylinder problem was a configuration fault.
  Routes A and C are unnecessary; continue with D for the cost of the survivors.
* Pair still collapses with `active/closing << 1` during the approach: Q1 (b) is the cause; the next test is the
  driver of the excess (raw closing for F > 1), measured against Gresho and Kepler.
* Pair collapses with `active ~ closing`: a real attraction exists (candidate: the 1/d pressure-jump lever force
  along the pair axis); use the pair ledger, do not add a repulsion on top.

No new code is needed, and it also re-bases section 3C.

## Summary

1. The cylinder test ran without the adopted repulsion and without the heat-exact identity because the cylinder
   path evaluates the operator before the defaults are installed. Fix the order and repeat the baseline.
2. The 2.3 reading is half right: the approach is probably kinematic, but a damping force with coefficient
   proportional to l/d does turn exponential collapse into a slow algebraic one; the weak point is the limited
   driver `active`, not the dependence on speed.
3. Route A is already contained in squeeze 2 and is its weaker term at low Mach number.
4. Route C's one-signed work follows from the undifferentiated channels; a complete potential would cure the
   drain but still needs an unjustified constant. Stop C and E.
5. Route D is the right complement, in the form "remove the closure residual or sharpen the bound"; the linear
   oscillator premise was already measured not to hold.

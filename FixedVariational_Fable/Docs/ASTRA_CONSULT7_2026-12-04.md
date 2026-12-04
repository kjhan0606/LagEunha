# Seventh consultation: generator pairs that stick together in subsonic stagnant flow — which direction? (2026-12-04)

Work tree `/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1`; chronological log `runs/JOBS.txt`.
Read-only review, addressed to two independent reviewers (Astra, Fable). The project lead asks for a **review of
the direction**: which of the routes below (or another one) should be developed to solve this problem?

Standing requirements (unchanged): one physics / algorithm for 1D, 2D, 3D and every standard test; self-consistent;
Occam; physically justified, no per-test patch, no tuned constant; exact total-energy conservation (outranks the
sign of entropy production); generators are the particles; no global iterative solve in production (local closures
only); 50-100 microseconds per generator per step; results comparable to the Riemann reference.

## 1. Method in brief

Generators i with fixed mass m_i, position x_i (moves with the cell velocity v_i), weight W_i, thermal energy U_i.
Cells are Laguerre (power) cells V_i(x, W); rho = m/V, P = (gamma-1)U/V. Dynamic variational (DV) operator:
pressure force sum_c P_c dV_c/dx_i plus a term from the weight rates; the weight rates dW/dt follow from a local
closure (faces follow the gas, m = 8 local sweeps); pair viscosity q_f = delta_f Z_i Z_j/(Z_i+Z_j) (delta = closing
speed along the face normal; the impedances carry the Hugoniot term, so q ~ rho c delta/2 for weak and
rho (gamma+1)/2 delta^2 for strong closing). Adopted "squeeze 2": the closing speed in q is multiplied by
F = max(1, l/d) (l = mean chord of the two cells along the face normal, d = generator distance) and only the excess
q(F delta) - q(delta) is applied, locally implicitly. Time integration: kick-drift-kick with local ticks; cells
whose step bound is below the macro step H form a patch (seeds + 3 rings, 2 guard rings) that is evaluated at the
ticks; exact energy ledger. The step bound contains the coupled frequency of a pair, omega ~ c A/(V d): the bound
is proportional to d/c for a close pair.

## 2. The new test and what happened

Subsonic flow past a cylinder (2D, Mach 0.3, 800 x 160 cells, box 20 x 4 periodic in y, cylinder radius 0.5,
slip wall, inviscid; gamma = 1.4, c = 3.33, inflow speed 1, cell size h = 0.025). Purpose: vortex shedding.

1. Until now a mesh with a solid body took whole-mesh steps (no patch). Pairs sliding along the wall reached
   d/h = 0.05 and the whole mesh ran at dt = 1.8e-4 (h/c = 7.5e-3). New switch `GFS_VAR_BLOCK_SOLID=1` (build v176b):
   a patch may contain wall cells. Macro step ~5e-4, 2.4 times less wall time, energy ledger exact (2e-13).
2. The run stopped itself at t = 3.92 (shear layers symmetric, reaching x ~ 6, no shedding yet). Cause: a pair in
   the dead water behind the cylinder, at (3.10, 1.90):
   - t = 2.48: d/h = 0.74, closing speed 0.08 (2.4 % of c); the closing speed falls as d falls (0.004 at d/h ~ 0.02);
   - from t = 3.09 the pair stays at d/h = 0.001 ... 0.04 for 0.9 time units, relative speed ~0.005, never separates;
   - the tick fell to 2e-6 and the heat identity of the weight closure failed its 1e-9 tolerance by rounding
     (1e-9 ... 4e-9). Without the patch the whole mesh would have gone to 2e-6.
   Counts at t = 3.2 (restart from t = 2.48): cells with d/h < 0.1 / 0.03 / 0.01 = 24 / 2 / 2.
3. Interpretation by Fable (not verified term by term): a free pair closing at 0.024 c would be stopped by the
   present repulsion within a few per cent of d (Delta u ~ c ln(d0/d)). The approach is therefore driven by the
   strain of the flow: u = s d, d ~ exp(-s t); observed u/d ~ 4 initially, decay rate of d ~ 7. The relative kinetic
   energy vanishes with d, so a force that depends on the closing speed cannot stop it, and a damping force has no
   restoring part. Symmetric pair viscosity (acts on separation too) is not the main cause: with it switched off
   the counts are 25 / 4 / 0.

## 3. Routes discussed with the project lead and what was tried

A. **Repulsion as a function of |u| and d** (lead): F = k mu u^2 l^n/d^(n+1). For strain-driven approach the
   stopping distance is d* = k^(1/n) l, independent of the strain rate and of c (the lead: "that distance is the
   shock thickness"; it is the von Neumann-Richtmyer quadratic term with the factor l/d; the constant would be the
   Hugoniot one, apply the factor l/d to the quadratic part of q only). **Not implemented yet.**

B. **Move the generator to the centre of mass in subsonic flow** (position shift, weights re-closed). History:
   (i) the lead tried mesh regularisation for about a month before 2026-09: amplified noise, results moved away
   from analytic values (origin of "generator = particle"); (ii) 2026-11-17 (`REPORT.md` below): one simultaneous
   relocation per accepted step with reclosure, RT test: pairs separate, but the relocation put in non-physical
   energy (+0.106 % in 99 steps, stopped by the 1e-3 gate), closing velocities remained. **Regarded as failed.**

C. **Restoring force towards the centre of mass** (lead; approved as a switch; implemented today, 2D only,
   `GFS_VAR_MESH_SPRING`, builds v177-v177d). Energy of a cell e_i = k_i |c_i - x_i|^2 (c_i centre of mass); force
   = -k_i d|s_i|^2/dx from the motion of the faces with the generators (analytic gradient verified against finite
   differences to 6 digits; forces sum to zero); the work of the forces of cell i's term is exchanged with the
   thermal energy of cell i (total energy exact, 1e-16); dependence of k on the state and of c on W not
   differentiated. Coefficients tried:
   - mode 0 (Hess & Springel 2010, eq. 33): k = beta0 U/V^(2/D);
   - mode 2: k = beta m sum_f A|dv|^2 / sum_f A d^2 (strain scale, real neighbours only);
   - mode 3: k = beta m <|dv|^2>_faces / V^(2/D) (relative kinetic energy scale).

   Gresho vortex 64^2, velocity L1 (%) at t = 0.6 / 1.2 / 1.8 / 2.4 / 3.0 (chaotic scatter late: +-0.4):

   | setting | 0.6 | 1.2 | 1.8 | 2.4 | 3.0 |
   |---|---|---|---|---|---|
   | default (no spring) | 1.55 | 2.39 | 3.12 | 4.08 | 5.21 |
   | mode 0, beta0 = 1e-3 | 1.98 | 3.52 | abort | | |
   | mode 0, beta0 = 0.01 | 5.33 | 9.96 | 14.6 | | |
   | mode 0, beta0 = 0.1 | 16.2 | 32.2 | 45.3 | | |
   | mode 0, beta0 = 1 | abort at t = 0.34 (U of a cell -> 0) | | | | |
   | mode 2, beta = 1 | 1.52 | 2.40 | 3.14 | 3.86 | 4.33 |
   | mode 2, beta = 10 | abort | | | | |
   | mode 3, beta = 0.1 | 1.54 | 2.41 | 3.19 | 4.18 | 4.53 |

   Cylinder restart t = 2.48 -> 3.2, cells with d/h < 0.1 / 0.03 / 0.01 at t = 3.2:

   | setting | counts | finished |
   |---|---|---|
   | no spring | 24 / 2 / 2 | yes |
   | mode 0, beta0 = 1e-3 | 6 / 0 / 0 (min d/h 0.067) | yes |
   | mode 0, beta0 = 0.1, 1 | | no (step collapse) |
   | mode 3, beta = 0.03 | 24 / 0 / 0 (but 0.001 at t = 2.81) | yes |
   | mode 3, beta = 0.1 | 18 / 0 / 0 (but 0.0004 at t = 2.81) | yes |
   | mode 2 or 3, beta = 1, 10 | | no |

   Failure of the strong settings: the thermal energy of single cells in the separating shear layer at the wall
   drains (0.0124 -> 0.0043 in 37 steps, then predicted negative). Fable's reading: in a shear layer the offset
   c - x is regenerated all the time, the spring keeps doing work of one sign, taken from ONE cell, while the kinetic
   energy it makes is dissipated into other cells by the pair viscosity. So the spring separates pairs (mode 0 at
   1e-3 clearly), but no coefficient passes both tests at a useful strength.

D. **Make the close pair cheap instead of preventing it** (Fable): the damage is the bound d/c of a pair that
   moves together. Integrate the stiff pair degree of freedom locally implicitly (no global solve). Not started.

E. Fable's next step if C is kept: distribute the work of the spring over the pairs that exchange the force
   (pairwise, with relative velocities) instead of one cell.

## 4. Questions

Q1. Is the reading of section 2.3 right (strain-driven approach; a speed-dependent force cannot stop it)? If not,
    what stops working at low Mach number in the present repulsion?
Q2. Which route should be developed: A, C (with which energy accounting and which coefficient), D, a combination, or
    something else? Rank them against the standing requirements. For each: does it stay exact in energy, is it
    one rule in 1D/2D/3D, what does it do to shocks (Noh, Sedov) and to shear (Gresho, Kepler, KH)?
Q3. For C: is there an energy accounting that removes the drain of single cells without a stored potential, or is a
    stored spring energy per cell (a new state variable) the honest form? Is the missing derivative of k and of
    c(W) the cause of the sustained one-signed work?
Q4. For A: is "factor l/d on the quadratic (Hugoniot) part only, compression only" consistent with the present
    pair viscosity and its transpose, and does it leave planar shocks unchanged (l = d there)? Does it actually
    hold a strain-driven pair at d* ~ l, and what does it do to a smooth strain flow (it resists strain below l)?
Q5. For D: which degree of freedom is stiff (bisector rotation omega ~ c A/(V d); pressure-jump slip), and can it be
    integrated implicitly pair by pair with exact energy and without changing the resolved flow?
Q6. The single most discriminating experiment.

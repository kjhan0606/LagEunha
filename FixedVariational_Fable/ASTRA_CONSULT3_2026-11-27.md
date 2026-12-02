# Third consultation: is "grazing generators in shear" the root problem, and is the block time step the right tool? (2026-11-27, night)

Work tree `/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1`; chronological log `runs/JOBS.txt`.
Read-only review. Addressed to two independent reviewers (Astra, Fable). The project lead asks:
**is the direction below right, and what should be done next?**

## 0. The project lead's direction (to be reviewed)

Verbatim, translated:

1. "KH / the cylinder are, in a sense, a problem of shear force."
2. "In a sense, most of the problems so far come from shear force (heating and geometric trouble caused by
   generators that graze past each other), so solving them needs a more radical approach. This is also why I
   proposed the block time step."
3. The proposal itself: "for shear or wakes use block time steps with kick-drift-kick; apply the drift (D) to ALL
   generators and the kick (K) only to the generator concerned. It differs from the standard way, but its
   advantage is that every particle is synchronised at every measurement time."

Standing requirements (unchanged): one physics / algorithm for 1D, 2D, 3D and every standard test; self-consistent;
Occam; no per-test patch, no tuned constant; exact total-energy conservation (outranks entropy sign); generators
are the particles (no steering); no global iterative solve in production (local closure only); cost within
50-100 microseconds per generator per step; results comparable to the Riemann reference at the evolution times of
the manuscript (Gresho 1.2, KH 2.5, RT 4, cylinder 3.5, 2D Sedov 0.1, 2D Noh 0.6, Kepler: dynamic Riemann 0.701 and
the 20 pi disc).

## 1. Method in brief

Generators i with fixed mass m_i, position x_i, velocity v_i, weight W_i (length^2), thermal energy U_i. Cell
volume V_i(x, W) is the Laguerre (power) cell; rho = m/V, P = (gamma-1) U/V.

- Pressure force: F_i = sum_c P_c dV_c/dx_i at fixed weights (derivative of the thermal energy; not pairwise
  antisymmetric: a face (i,j) gives F_i + F_j = (P_i - P_j) A e, zero only after summing a closed cell).
- Artificial viscosity: face response with a linear velocity fit per cell, pair signal speed, impedance split of
  the heat; no floor, no strain switch.
- Weights: rate law. With (Dw)_f = (w_i - w_j)/(2d) (face normal speed produced by weight rates),
  `D^T M D (w_dot - w_kin) = D^T A J`: kinematic part = least-squares fit of the weight rates to the normal
  speed of the fluid relative to the bisector (two one-sided velocity reconstructions); slip part = relaxation of
  the jump J of the two linearly reconstructed pressures at the face with M_f = A (z_i + z_j) g_f/(4 d^2)...,
  z = rho c (pair impedance), g = d/chord. Heat of the slip and the reaction on the generators are the transposes,
  so the power identity sum(F.v) + sum(Udot) = 0 holds for any symmetric positive approximate inverse.
- Local closure: the graph is "solved" by 8 damped-Jacobi sweeps from zero (B_8 = 1/2 sum_{k<8} T^k diag^-1,
  T = I - diag^-1 L/2); provisionally approved by the lead. New today: an edge whose conductance exceeds half of
  the diagonal of both its cells (a close pair, K ~ 1/d^2) is relaxed as a 2x2 block ("pair blocks",
  parameter-free, same heat decomposition).
- Integrator: explicit midpoint with one global step and a per-cell kinetic closure (exact total energy), or the
  block KDK prototype of section 3.
- The Riemann reference (manuscript) is fixed-mass with HLLC-type faces; every stage it solves the weights
  GLOBALLY (Newton / PARDISO, 1e-11) so that the geometric volume equals a transported material volume.

## 2. Status of the standard tests (dynamic variational, 8 sweeps + pair blocks unless noted)

| test | variational | Riemann | remark |
|---|---|---|---|
| 1D nine tests (density L1) | sod .0047, blast .0287, noh .0051, shu .0050, lax .0032, double fan .0189, collision .0041 | .0069, .0500, .0040, .0059, .0056, .0255, .0041 | 9/9, 0 retries, energy exact |
| 2D Gresho, L1 % at t=.6/1.2/1.8/2.4/3.0 | 1.59 / 2.48 / 3.27 / 3.88 / 4.49 | 1.66 / 2.39 / 2.96 / 3.41 / 3.99 | step at the cap throughout; WITHOUT pair blocks: 1.62 / 2.59 / 3.41, dead at t=1.81 |
| 2D Sedov t=0.1, radial rho / P L1 | 2.12 / 2.61 % | 3.27 / 1.95 % | cells with rho>4: 106 vs 128 |
| 2D KH (rho 1|2), density L1 vs Riemann | .054 % (t=1.0), .075 (1.2), .116 (1.35), .334 (1.725) | - | DIES at t=1.757 (1.468 without pair blocks); target 2.5 |
| 2D RT (walls, g) vs Riemann | .003-.025 % up to t=1.25 | - | with the centroid potential the run is at t=3.8 of 4; see 4.4 |
| Mach-3 cylinder, near-field L1 rho / P | .26 / .38 % at t=0.2 | - | DIES at t=0.202; target 3.5 |
| Kepler disc, L1(v) in 0.8<R<1.2 | 1.56e-7 at t=0.701 (block KDK), 4.7e-7 (midpoint) | 1.55e-7 (manuscript, t=0.701) | long run: see 4.3 |
| 3D Sedov 32^3-equivalent shell | 12 % of the shell cells over-dense (rho>4) at t=.008 | fewer | unchanged by pair blocks |
| 3D Noh 64^3 | plateau 58.6 (exact 64) | better | open |

Cost per step: 2D 21.8 us/generator (GIZMO 14.6), 3D 94 us (GIZMO 334).

## 3. Block time step with KDK as proposed by the lead (2D prototype, today)

`GFS_VAR_BLOCK_KDK=L` in `src2d/host/Exam/NativeU64/gfs_variational_pressure_native.inc` (function
`gfs_vp_block_kdk`, excerpt attached). One call = one synchronised macro step H = N h_f, N = 2^Lmax; cell step
h_i = H/2^L_i from its own bound, face neighbours differ by one level at most, in-step refinement at aligned
ticks.

- D: at every fine tick ALL generators drift (x += h_f v with the half-kicked velocity; W += h_f W_dot held,
  AB2-extrapolated); gravity at the generator is integrated inside the drift (uniform field exactly, central
  potential with KDK substeps).
- K: only a cell whose own step ends at the tick is kicked, with its complete force at that instant.
- The operator is evaluated on the whole synchronous mesh at every tick (no active-set saving yet).
- Energy: thermal energy takes weight x Udot every tick; the mechanical work weight x F_hyd.v goes to a per-cell
  pending account from which each kick takes its own kinetic-energy change; the account is added to U at the end
  of the cell's step. Total energy exact (dE = 0 printed every macro step). Momentum is NOT exactly conserved
  across level boundaries (different quadratures of forces that cancel only instant by instant).

| test | midpoint | block KDK | operator evaluations |
|---|---|---|---|
| Gresho t=0.6, L1 | 1.620 % | 1.621 % (3 levels), 1.622 % (1 level) | 9600 -> 3000 |
| 2D Sedov t=0.1, rho / P | 2.12 / 2.61 % | 2.10 / 2.60 % (4 levels) | 4580 -> 1319 |
| Kepler t=0.701, L1(v) | 4.7e-7 | 1.56e-7 | 936 -> 217 |
| KH t=1.2 / 1.35 vs Riemann | .0752 / .1159 % | .0752 / .1185 % | wall time ~10x less |
| KH roll-up | dies 1.757 (0 retries until then) | 1.41-1.50 with 100+ retries | block is LESS robust here |

Measured potential of block steps (cells below the cap; reduction of cell updates, own / with an 8-ring weight
stencil): KH roll-up t=1.4: 397 of 32768 cells need less than the cap, x3.5 / x3.1; Gresho late: 52-76 cells,
x4.3-5.8 / x3.2-4.1; Kepler: bounds spread over 7 levels, x8.7 / x5.6; cylinder: x5.4 / x5.0.

## 4. The failures (what is measured)

### 4.1 Common anatomy

In every failure a few CLOSE pairs (d << h) reach a large ownership ratio s = |W_i - W_j|/d^2 (s > 1: the generator
is outside its own cell; the face sits s d/2 beyond the midpoint). Then the step collapses and a cell becomes
empty or its thermal energy negative (example, KH: U = 1.0e-3, -P Vdot = -764, step 1e-6). A face far outside a
rotating close pair sweeps volume at ~ s dv_perp/2.

Time resolution does not rescue the pass: in Kepler the global step fell to 1e-11 and in KH to 1e-7..1e-9 with the
cell still lost. Pair blocks cure uniform-density Gresho completely but not KH (1.468 -> 1.757), not the cylinder
(0.202 unchanged), not Kepler (8.14).

### 4.2 Where

- KH: in the roll-up of the density interface (rho 1 | 2), ratio 0.03 (t=1.0) -> 0.65 (1.26) -> 11 (1.35) -> 50-170.
- Cylinder: mirror-twin cells at (3.150, 2 +- 0.156), 0.17 behind the surface near +-14 degrees from the rear axis:
  close pair d = 0.0226 (cell size 0.064-0.082), rho 0.13 vs 0.22, P 0.0074 vs 0.016; ratio grew LINEARLY from 0.30
  (t=0.025) to 6.3 (t=0.2).
- Kepler (P = 1e-6, Mach ~ 800): weights of the bulk disc stay tiny; growth and failure sit in the outer density
  taper (rho 1 -> 0.01 over 0.3, neighbour density ratio ~1.5) and next to prescribed boundary rings. |W|/h^2
  (max) at t=17.3 with the outer taper prescribed: R .258-.27: 15 (one cell from the frozen ring); .27-.30: .82;
  .3-.4: .30; .4-.6: .07; .8-1.2: .025; 1.6-2.0: .005 (weights grow slowly with accumulated shear everywhere).
  With only the uniform disc 0.5 <= R <= 2 evolved: t = 24.5 (3.9 orbits) so far, ratio 0.2, 0 retries, block KDK.
- Uniform-density Gresho (strong shear): survives to t=3 with pair blocks at 1.13x the Riemann error.

### 4.3 What survives long shear

| variant | Gresho long | Kepler | KH roll-up | cylinder | shocks |
|---|---|---|---|---|---|
| rate-law weights (final) | dead 1.81 | dead 8.65 (taper) | dead 1.47 | dead 0.20 | good |
| + pair blocks | passes t=3 | dead 8.14 | dead 1.76 | dead 0.20 | unchanged |
| + volume matching to the INITIAL volume (8 local sweeps of H dW = V0 - V, workless) | passes (4.91 % at 3) | passes 8.65; dies at 16 in the taper | not valid (compressible) | not valid | - |
| + matching to a transported material volume (kinematic, or kinematic + acoustic slip flux) | drifts (3.0 % at 1.2) | - | running | dead 0.219 | - |
| local ownership constraint |s| <= 1 (multipliers + reaction) | dead 1.58 | dead 8.65 | dead 1.34 | dead 0.65 | ok |
| FIXED weights W = 0 (the 2026-11-04 Kepler 20 pi run was this, RK4 and block KDK gave the same 3.4e-7) | 5.8 % at 0.6 | alive at t=27 (1-3e-6), step starts to drop | - | alive at 1.36 (1.4-1.6x worse than dynamic) | 1D sod/blast/noh/shu stall (pair collapse), 2D Sedov step 3e-7 |

### 4.4 Gravity and walls (found today)

- Centroid potential (the RT law) in the cold disc: an unbalanced load on the weights, the disc is destroyed;
  potential at the generator fixes Kepler (L1(v) 1e-4 -> 1e-7).
- Generator potential in RT: the wall rows sink at a constant 5-7e-4 until they reach the wall (t=2.83). Reason: a
  wall-adjacent generator moves only one face, pressure force (P_1 - P_2) A/2 = m g/2 against gravity m g; the
  missing pressure step is relaxed by the slip, so the generator falls at g h/2c = 7.5e-4. Centroid potential:
  rows stay, RT passes 2.0 and 2.83 with 0 retries. A "wall leverage" rule (wall cell feels m g_n/2) reduces the
  drift 3x but does not remove it. A single gravity law is open.

## 5. Evidence for and against the lead's direction (my reading, to be challenged)

For: every open failure is in sheared flow and starts in close pairs created by generators passing each other;
uniform flow and shocks are fine; fixed weights (no weight dynamics) survive the same shear; the cost of the
passes is concentrated in ~1 % of the cells, which is what block steps address (x3-9 fewer updates).

Against / qualifications: (a) shear alone is not sufficient: sheared uniform density (Gresho, the bulk Kepler
disc) is healthy; failures need a density / entropy contrast or an artificial boundary in the shear. (b) Resolving
the pass in time does not save the cell (steps of 1e-7..1e-11 were reached), so the block step looks like a cost
tool, not a cure; in the KH roll-up the block prototype is less robust than midpoint. (c) what kills the cell is
the weight state of the pair (s >> 1), i.e. the weight law (rate law integrated with an inexact local closure),
not the force integration; the Riemann reference avoids it with a holonomic volume constraint solved globally.

A parallel multi-agent forensic analysis of the KH and cylinder failures and a conservation audit of the block
integrator are attached below if finished (section "Forensics").

## 6. Questions

1. Is the lead's diagnosis right: are grazing generators in shear (heating + geometry of the pass) the common root
   of the KH, cylinder and long-disc failures? What exactly is the "shear force" problem in this operator
   (tangential force of the non-pairwise variational force on a close pair, viscous response to the pass,
   transport of the weights), and what is the single most decisive measurement?
2. The block time step (drift all, kick only the due generator): is it a sound integrator for this operator?
   Conservation: energy is exact by per-cell booking, momentum is second order at level boundaries; is that
   acceptable, and what is the simplest change that makes momentum exact? Can a block step cure a grazing pass, or
   only make it affordable? Why is it less robust than midpoint in the KH roll-up?
3. What "radical" treatment of a grazing pair would you propose that satisfies the standing requirements (one law
   in 1D/2D/3D, no tuned constant, exact energy, no steering, local)? Candidates we see: (i) weights of a close
   pair tied (the pair is one node of the weight graph; its internal face is the bisector), (ii) holonomic weights
   (position-level volume constraint relaxed locally) with a physically defined target volume, (iii) fixed weights
   plus something that prevents pair collapse in compression, (iv) something else.
4. Rate law versus holonomic weights: the rate law accumulates a weight state that nothing bounds; volume matching
   bounds volumes but needs a target (initial volume works only for divergence-free flow). What target is right
   for compressible flow in a variational scheme whose thermodynamic volume IS the geometric volume?
5. Gravity: generator potential (cold discs) versus centroid potential (walls). Is there one consistent law?
6. Priorities: what would you drop, and in which order would you attack KH 2.5, cylinder 3.5, Kepler 20 pi, the
   3D Sedov over-density, with the least machinery?

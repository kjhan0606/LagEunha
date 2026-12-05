# Eighth consultation: generator pairs collapse on the no-slip wall near the front stagnation point (viscous cylinder, Re 20) — how should this be solved? (2026-12-06)

Work tree `/gpfs/<user>/LagForce/FixedVariational_Fable_20261125_v1`; chronological log `runs/JOBS.txt`.
Read-only review for Astra. The project lead asks: **what is the right way to solve this problem?** A ranked list of
routes with reasons, and the single most discriminating experiment.

Standing requirements (unchanged): one physics / algorithm for 1D, 2D, 3D and every standard test; self-consistent;
Occam; physically justified, no per-test patch, no tuned constant; exact total-energy conservation (outranks the
sign of entropy production); **generators are the particles (no steering of generators towards centroids)**; no
global iterative solve in production (local closures only); 50-100 microseconds per generator per step; results
comparable to the Riemann reference.

## 1. Method in brief (see consultation 7 for more)

Laguerre (power) cells V_i(x, W); generators move with the cell velocity; weights W_i follow a local closure (8 damped
Jacobi sweeps); rho = m/V, P = (gamma-1)U/V. Pressure force = sum_c P_c dV_c/dx_i plus the weight-rate term. Pair
viscosity q_f = delta Z_i Z_j/(Z_i+Z_j) with the Hugoniot impedances; adopted **squeeze 2** (the head-on repulsion,
default since 2026-12-03): the closing speed is multiplied by F = max(1, l/d) (l = mean chord along the face normal,
d = generator distance) and only the excess q(F delta) - q(delta) is applied, locally implicitly (factor 1/(1+h Lambda)).
Kick-drift-kick with local ticks (patches of cells whose bound is below the macro step; exact energy ledger).

Solid body: the cylinder is a fixed **128-gon** (vertices on the circle of radius 0.5 centred at (2.5, 2); facet
sagitta 1.5e-4). Cells are clipped by the polygon (`vp_cylinder_clip`). Pressure reaction of the wall = derivative of
the cut volume (no extra wall force). **Generator contact** (`gfs_fixed_cylinder_contact`, called after every drift):
a generator that ended inside the polygon is mirrored across the nearest facet line and its inward normal velocity
is removed (inelastic; the lost kinetic energy becomes heat of its cell), see the source excerpt.

Physical viscosity with a solid body (`vp_viscosity_open.inc`, build v197): LS-gradient stress with its exact
transpose, Q = V tau:G >= 0; no-slip image at wall faces; heat conduction chi = nu between neighbours. Since v193-v197
two limits keep the step from collapsing on thin cells (both energy-conserving): conductance of a face limited to
kappa(1/m_i + 1/m_j) <= 0.5/h, and the stress of cell i scaled by phi_i = min(1, 1/(h M_i)) (M_i = largest row term
of the viscous operator of cell i; h = the step the rates are applied over). Before these limits the same close pairs
made the step collapse (explicit diffusion bound ~ d^2/nu, consultation 7 and the v186-v194 entries of the log).

## 2. The run and the failure

Subsonic viscous flow past the cylinder: box 20 x 4 (periodic in y; inflow and outflow sample columns), 800 x 160
generators (mean spacing h = 0.025), Mach 0.3 (c = 3.33, inflow speed 1), nu = 0.05 (Re = U D / nu = 20), no-slip
wall. Build v197 (adopted 2D build). The run reached t = 10.4888 and stopped: every retry of the macro step (down to
H = 4e-7) failed in a patch evaluation with failure 4, the clip of two cells by the wall:

    [cylinder geometry] clip of cell 14 at (2.0049689,2.07043785) failed: reason 4 value 2.22045e-16
    [cylinder geometry] clip of cell 15 at (2.00496924,2.07043732) failed: reason 4 value 2.22045e-16

Reason 4 = `fv_cell_moments(g,2)` of the clipped polygon failed (the volume itself matches, value ~ 1e-16).

Drag before the stop: Cd = 2 F_x = 3.50 +- 0.04 over t = 4..10 (pressure 2.3, viscous 1.2); the wake is smooth and
symmetric. The run slowed from 1.2 to 0.43 time units per hour over t = 4.5..10 (more retried steps near the front).

## 3. Evidence (all numbers from the snapshots; tables in the context file)

1. The failing cells belong to generators ids 64074 / 64075 at (2.004969, 2.070437): separation 7.0e-7 = 3e-5
   sqrt(V) (sqrt(V) = 0.024), closing speed 1.4e-2, 0.141 rad above the front stagnation point (a polygon vertex sits
   exactly at the stagnation point; the next vertices are at 0.049, 0.098, 0.147 rad).
2. Both generators sit ON the wall: signed distance to the polygon 1e-9..1e-8 sqrt(V) for long periods (generator 2
   from t = 5.4, generator 1 from t = 9.5). No generator is ever inside the polygon. Their separation / sqrt(V) was
   ~0.2 until t = 8.5, 1e-3..1e-2 from t = 9.3 (both on the wall, sliding along the facet towards the vertex at
   0.147 rad), 3e-5 at the stop. Their weights and U/m are equal to 3 digits; velocities fluctuate with amplitude
   ~1e-2 and changing sign.
3. Census in the front region (x < 2.5, within 0.15 of the wall), r = (nearest-neighbour distance)/sqrt(V): pairs
   with r < 0.03 grow from 2 (t = 4.5) to 11 (t = 10); r < 0.01 from 0 to 5; the smallest r falls from 2e-2 to 3e-5.
   Every r < 0.01 pair is on the wall just above the stagnation point.
4. The generators in front of the stagnation point thin out: 16 -> 5 generators in x 1.90-2.0, |y - 2.02| < 0.08
   between t = 4.5 and 10.49, while every cell volume there stays normal (5.6e-4..5.8e-4): the weights carry the cells
   away from their generators, which line up along streamlines and on the wall.
5. The squeeze is active in this run ('[squeeze] faces with excess ... smallest implicit factor 3e-7 .. 0.94').

## 4. My reading of the mechanism (please check)

(a) Lagrangian kinematics: at a stagnation point parcels approach the wall; with a no-slip wall the leading parcels
stall, followers arrive behind them. In the continuum parcel centres approach the wall only asymptotically; here the
generator moves with the cell's mean velocity, which is not zero at the wall, so it reaches the wall in finite time.
(b) The contact rule then keeps it there (inelastic: normal velocity removed, mirrored by the overshoot), so wall
generators accumulate with clearance ~1e-9 sqrt(V) and slide tangentially with noise-level velocities.
(c) Nothing in the variational energy resists the approach of two generators: cell volumes do not depend on their
separation (the bisector or power face just reorients); the squeeze damps the closing speed but is attenuated by the
implicit factor and acts on a filtered closing speed; the stress limit (v195-v197) removed the stiff viscous damping
of the pair's relative motion that thin cells had before.
(d) A pair finally reaches the degenerate limit of the clipped geometry (3e-5 sqrt(V)).

## 5. Routes I can see (not exhaustive; none implemented)

R1. **Merge (derefine)** two generators when their separation falls below a small fraction of sqrt(V): one particle
    with the summed mass, momentum, volume and energy (kinetic energy of the relative motion -> heat), mass-weighted
    weight / tracer. Exact conservation, same rule in 1D/2D/3D; changes the particle count; needs a threshold.
R2. **Change the contact rule**: elastic reflection of the normal velocity (energy-conserving bounce) instead of the
    inelastic stop, so wall generators do not accumulate with zero clearance; or no generator on the wall at all
    (what is the consistent condition for a generator next to a no-slip wall?).
R3. **Stronger / different pair repulsion** for pairs along a wall (squeeze 2 does not prevent this collapse).
R4. **Robust geometry for slivers** (clip moments of nearly degenerate polygons): postpones, does not remove the
    approach; coincident generators remain singular.
R5. Mesh regularisation (centroid force / mesh spring): stopped by the project lead on 2026-12-04 after both
    reviewers advised against it; centroid steering failed in the history (non-physical energy).

## 6. Questions

Q1. Is the reading of section 4 right? Is there an error in the discretization that produces the tangential noise
    (~1e-2) of the wall generators, or in the contact rule, that should be fixed first?
Q2. Why does squeeze 2 not stop this collapse? Check its excess and implicit factor for two generators that approach
    each other along a wall (excerpts of `original_wall.inc` and `face_response.inc`).
Q3. Which route (R1-R5 or another) satisfies the standing requirements best? Rank them with reasons. If the contact
    rule is part of the problem, what should replace it (energy and momentum accounting included)?
Q4. The single most discriminating experiment (we can restart from the segment-end snapshot at t = 10 and reach the
    failure at t = 10.4888 in about one hour on 16 cores).

# Twelfth consultation: is generator merging the right direction for the subsonic cylinder, and is the wall gathering a subsonic effect or a boundary-condition defect? (2026-12-07)

Read-only. Your shell sandbox cannot read our files; everything you need is in this memo. Use web search where it helps and
mark what you verified against a source. Answer in English, concise, ordered by importance.

Standing requirements: one physics / algorithm for 1D, 2D, 3D and every test; self-consistent; Occam; physically justified,
no per-test patch, no tuned constant if avoidable; exact total-energy conservation; generators are the particles (fixed mass,
generator moves with the cell velocity); local closures only (no global solves); 50-100 microseconds per generator per step.

## 1. Method and wall treatment
Fixed-mass cells on a Laguerre (power) diagram; cell i has m_i, v_i, U_i and a power weight W_i. Dynamic variational (DV)
operator: pressure force = -dU/dx at fixed W; W evolves by a local rate equation (kinematic least-squares part that makes
faces follow the reconstructed fluid velocity + pressure-jump part at the acoustic contact speed); pair viscosity with a
head-on "squeeze" factor max(1, l/d). Physical viscosity (Navier-Stokes) by explicit face fluxes.
Solid body: a fixed 128-gon (radius 0.5) is SUBTRACTED from the Laguerre cells (no wall generators, no ghost layer). A solid
facet carries the cell pressure, a mirrored pair viscosity (mirror image of the cell across the facet), and for no-slip the
viscous stress against zero wall velocity. A generator that drifts into the polygon is put back on the fluid side and its
inward normal velocity is removed (inelastic contact; the kinetic energy goes to the heat of the cell).

## 2. Tests and what happens
A. Mach-3 inviscid flow past the same cylinder, free-slip wall, run to t = 3.5 (stream speed 1, diameter 1): completes; agrees
   with a Riemann-based reference to ~2 %. Final state: 3 generator pairs closer than 0.03 cell sizes, 14 closer than 0.05,
   smallest 0.020.
B. Mach 0.3, Re 20 (viscous, no-slip wall), 800 x 160 generators, cell size h = 0.025: generators accumulate at the FRONT
   stagnation point on the wall; at t = 10.5: 16 pairs < 0.03 h (smallest 0.005 h), six generators within 5e-4 of one wall
   point, their cells 1-2.6 h away from them; the run fails at t = 10.77 (degenerate faces, step collapse).
C. Other completed tests (no walls or reflecting box walls), smallest nearest-neighbour distance / sqrt(V) in the final state
   [pairs < 0.03, < 0.05]: Sedov 0.096 [0, 0]; Gresho 0.068 [0, 0]; Noh 0.050 [0, 4]; 2D Riemann problem 0.016 [4, 11];
   Kepler disc 0.0051 [8, 14]; Kelvin-Helmholtz 128x256 0.0038 [14, 32]; KH 256x512 Re 1e5 0.0018 [102, 195]. These runs
   complete with such pairs (local time steps absorb them).

## 3. Diagnosis so far (case B)
- Tracer test (passive tracers seeded at generators and at cell centroids, advected with the reconstructed velocity): for
  cells arriving at the stagnation zone the generator stays with its tracer (0.05 h after 0.7 time units) while the cell
  centroid leaves its tracer by 0.2 h (= the growth of the generator-centroid offset); for cells already in the zone
  (offset ~0.8 h) centroid - tracer reaches 1 h, generator - tracer 0.3 h. Tracers themselves do not accumulate quickly
  (nearest-neighbour p10 0.07 -> 0.09 h; minimum 0.024 -> 0.011 h in 0.7 time units).
- So the CELL (geometry) leaves the fluid, the generator follows the fluid. Structural reason (independent reviewer):
  U depends on volumes only and the weights can give any volumes for any generator positions, so generator positions at
  fixed volumes are neutral (no restoring force); a material face needs Wdot_i - Wdot_j = 2 (W_i - W_j) n.S.n + 4 d n.S.t,
  a graph gradient only for isotropic strain: one weight per cell cannot follow a non-isotropic strain.
- At a no-slip stagnation point the continuum flow itself has u_n ~ -a n^2: material approaches the wall and never leaves;
  fluid elements become thin sheets.

## 4. Mechanisms tried on case B (all default-off switches)
| mechanism | result |
| elastic contact at the wall | fails earlier (t = 10.70) |
| head-on squeeze also against the mirror image on solid facets | from t = 0: gathering EARLIER (t ~ 3); from the t = 10.5 state: passes 10.77 |
| reflection of the normal velocity inside a shell f sqrt(V) (f = 0.1, 0.25) | from t = 10.5: fails at 10.714; from t = 0: stalls at t = 3.6 |
| ownership bound |W_i - W_j|/d^2 <= 10 with multipliers | stiff, multiplier runaway in KH; withdrawn |
| offset spring e = 1/2 gamma P |x - c|^2, work exchanged with the heat of the cell | drains thermal energy; fails at t = 2.3 |
| MERGING: generators closer than 0.05 sqrt(V) merge (mass, momentum summed; relative kinetic energy -> heat; merged weight and position fitted so that the outer faces stay) | runs to t = 14 (the only one); at t = 14 no pair < 0.05 h; largest merged cells 5-6 h^2, sitting on the wall; bursts of rejected steps caused by single wall cells; density field smooth except a rough patch at the front stagnation point and a few low-density cells on the wall behind separation |
A fixed-weight (Voronoi-like) variational run of B and an inviscid free-slip Mach 0.3 run with the Riemann operator are
running (the Riemann run is at t = 2: no pair < 0.03 h yet).

## 5. Questions
Q1. Is merging the right direction, or a symptom treatment? Judge against the literature (viscous AREPO cylinder with
    stationary generator layers; SPH with fixed/dummy wall particles; Lagrangian/ALE remap; de-refinement in AREPO/GIZMO/RICH)
    and against our constraints. If merging is used, must it be paired with splitting to keep resolution, and what criterion
    is principled (distance, cell aspect ratio, mass ratio)?
Q2. Is the gathering specific to (a) subsonic flow, (b) viscosity / no-slip, (c) a stagnation point on ANY wall, or (d) our
    boundary formulation (polygon subtraction, no wall generators, generator contact rule, cell velocity used as generator
    velocity at the wall)? Which of the facts in sections 2-4 discriminate, and what single run would decide (e.g. Mach 0.3
    inviscid free-slip with the DV operator; Re 20 with a free-slip wall; Mach 3 run much longer; a flat no-slip wall with a
    stagnation-point flow)?
Q3. If it is the boundary condition: which wall formulation fits our method best - a layer of stationary wall generators with
    fixed geometry and exchange only through faces (as in viscous AREPO), mirrored generators, or something else - and how
    would it keep exact energy conservation and the fixed-mass rule (no mass flux through faces)? With fixed mass and no
    flux, can a stationary layer exist at all next to moving cells?
Q4. Your recommendation in order, with the smallest decisive tests.

# Ninth consultation: the mesh degrades in the front stagnation zone of the Re 20 cylinder (rough upstream density) — conservative merging / splitting of generators, or something else? (2026-12-06)

Work tree `/gpfs/<user>/LagForce/FixedVariational_Fable_20261125_v1`; chronological log `runs/JOBS.txt`.
Read-only review for Astra. Two figures are attached to the prompt (described in section 3 in case they do not reach you).

Standing requirements (unchanged): one physics / algorithm for 1D, 2D, 3D and every standard test; self-consistent;
Occam; physically justified, no per-test patch, no tuned constant; exact total-energy conservation (outranks the sign
of entropy production); **generators are the particles (no steering of generators towards centroids;** an earlier
centroid-drift attempt produced non-physical energy and was rejected by the project lead); no global iterative solve
in production (local closures only); 50-100 microseconds per generator per step; results comparable to the Riemann
reference.

## 1. What happened since consultation 8

Your reply 8 (attached) said: fix the diffusion stability treatment first; elastic contact as the impermeability
fallback; neither guarantees separation. Results of the 2 x 2 experiment restarted from t = 10 of the production run
(800 x 160 generators, mean spacing 0.025, Mach 0.3, nu = 0.05, no-slip 128-gon of radius 0.5 at (2.5, 2)):

| arm | diffusion limits | contact | patches / tick depth | result |
|---|---|---|---|---|
| A | caps of v197 | inelastic | default rings, 2^6 | collapse at t = 10.4888 (322 failed steps), as in production |
| B | caps | elastic | default | stopped at t = 10.0002 (clip failure) |
| C | **none** | inelastic | default rings, 2^6 | **reached t = 10.5, no failed step** |
| D | none | elastic | default | no failure up to t = 10.31 (stopped by us for machine load); the tracked pair got *closer* (d/sqrt(V) 4.8e-4) than in C |
| E | row-sum limits (your point: bound the sum) | inelastic | default | reached t = 10.5, but viscous drag 17 % low |
| G | none | inelastic | pair-only patches, 2^8 | reached t = 10.5, 6 retried steps |

So the collapse of the *run* was the invalid caps (your first defect), and it is gone when the exact diffusion is
integrated with local ticks (C, G). The project lead approved removing the caps (after regression).

## 2. The remaining problem (this consultation)

The project lead looked at the density map and said: "the upstream density map of the subsonic cylinder is too rough".
Measured (cell density against the median of its 8 nearest generators): far upstream the scatter is 1e-4; within 0.1
of the wall it is 0.5-0.8 % (median) and 1.5-2.9 % (90th percentile), with single cells 6 % low. It is the same with
and without the caps (A and C), with ring and pair patches, and was already there at t = 4.5 (long before any
failure). It is not a plotting artefact: the second figure draws the actual power cells.

Mesh statistics (file `runs/cyl_front_evidence_2026-12-06.txt`, attached; power cells rebuilt from x and W of the
snapshot, areas equal the stored volumes to 1e-14 away from the wall):

| zone (run C, t = 10.5) | nearest generator / sqrt(V), median (p10) | generators inside their own cell | centroid-generator offset / sqrt(A), median (p90) | cell aspect, median (p90) |
|---|---|---|---|---|
| far upstream (x 1.3-1.6) | 0.73 (0.63) | 313 of 313 | 0.006 (0.016) | 1.9 (2.5) |
| ring 0.15-0.30 from the stagnation point | 0.41 (0.21) | 177 of 215 | 0.23 (0.88) | 3.6 (7.4) |
| stagnation zone (< 0.15 from (2, 2)) | 0.15 (0.010) | **19 of 58** | **1.2 (2.5)** | 4.3 (7.5) |

The same numbers at t = 8.0, 8.5 and 10.0 of the capped production run are in the evidence file: the zone is in this
state at all times (quasi-steady), it does not keep getting worse on average, but the closest pairs do
(nearest/sqrt(V) p10: 0.087, 0.070, 0.027, 0.010).

Structure seen in the figures and the listing:
- Upstream of the body the generators arrive on a regular lattice. In the ring zone they line up in **chains along
  the streamlines that bend around the body** (neighbourhood anisotropy of the 6 nearest generators: median 8-11,
  p90 40-50): dense along the chain, sparse across.
- In the stagnation zone two such chains and the wall carry almost all generators, and the area between them is
  covered by **large irregular cells whose generators are elsewhere** (2 of 3 generators are outside their own cell;
  the cell centroid is more than one cell size away). The cell volumes are ordinary (sqrt(V) 0.023-0.025 everywhere):
  the weights W do the work of keeping V = material volume while the generators bunch.
- On the wall near (2.005, 2.069) there is a **cluster of six generators within 5e-4** (ids 64074, 64879, 64075,
  64078, 64076, 63277; distances 0.005-0.025 sqrt(V); velocities ~ 1e-3; they have been there since before t = 10,
  see evidence of consultation 8). These six cells are the low-density cells (rho 1.03-1.05 in a region of 1.11-1.12).
- The high-density cells (1.15-1.19) are members of close pairs too (nearest 0.01-0.03 sqrt(V)).
- Needle cells (aspect 6-10) appear between chain members.

Our reading (to be checked by you): the stagnation point is a hyperbolic point of the flow. Material lines are
compressed along the incoming direction and stretched along the wall, and with no-slip the fluid at the wall does not
leave. Generators that are particles inherit that: spacing across the stagnation streamline grows without bound,
spacing along it shrinks, and near the wall the residence time is unbounded. The power-diagram weights can keep the
volumes, but the cells are then no longer around their generators, and the cell quantities (m, U per cell; velocity
attached to the generator) lose their meaning as local averages: the velocity that moves a cell's mass is the
velocity of a point more than one cell size away. The density scatter would then be a representation error, not a
time-integration error (it does not change with caps on/off, tick depth, patch type).

## 3. The figures (attached)

1. `figs/subcyl/front_rough_20261206.png`: scatter of density against the neighbour median, upstream region, four
   snapshots (t = 4.5 production, A t = 10, C t = 10.5, G t = 10.5): smooth far field (1e-4), rough band hugging the
   front half of the wall (0.5-3 %).
2. `figs/subcyl/front_cells_20261206.png`: region x 1.55-2.15, y 1.55-2.45, A (t = 10) and C (t = 10.5). Top: the
   actual power cells coloured by density (1.04-1.12), generators as white dots. Bottom: the earlier painting by
   nearest generator. Regular hexagonal-like cells left of x = 1.8; from there to the wall the dots form curved
   chains, and in front of the stagnation point (2.0, 2.0) the cells are large irregular polygons with few dots
   inside, dots lying on two arcs and on the wall.

## 4. Candidate routes we see

R1. **Conservative merging and splitting of generators** (the route you called R1 before). Merge two generators that
    have become one in practice (mass, momentum, total energy summed; kinetic-energy deficit to heat); split a cell
    where the generators have left a void. Concerns: a criterion without a tuned threshold; entropy production of a
    merge; where to put the new generator and what weight / velocity gradient to give it; exactness of the energy
    ledger inside local ticks; the same rule in 1D (ordering only) and 3D; determinism across MPI ranks; particle
    identity is used for passive dye and diagnostics.
R2. **Wall contact rule.** Elastic reflection (your suggestion) was tried (B, D): pairs got closer, not farther.
    Something that lets wall generators leave tangentially? With no-slip their tangential velocity is physically ~0.
R3. **Use the weight freedom differently.** The local closure moves W so that V follows the material volume (m damped
    Jacobi sweeps, see excerpt). Is the displacement of cells from generators an avoidable outcome of that closure
    (a gauge it leaves free), or is it forced once the generators bunch? Is there a parameter-free local term that
    penalises |centroid - generator| through W only (not through the generator positions), keeping volumes?
R4. **Accept and document**: the scatter is 0.5-3 % in a band of 4 cells at the front of a no-slip body; drag is an
    integral and may be insensitive. Report it as a limitation of particle = generator at stagnation points.
R5. Something we have not thought of (for example a different interpretation of the generator velocity: point value
    against cell average, which you raised in reply 8).

## 5. Questions

Q1. Is our reading of section 2 right? Which part of the density scatter is forced by particle = generator in a
    stagnation flow, and which part (if any) is a defect of the current discretisation that should be fixed first
    (for example: the six-generator wall cluster with rho 1.03-1.05; the velocity being a point value used as a cell
    average; the contact rule)? Is the same degradation expected in the inviscid free-slip case and at a 3D
    stagnation point, and in 1D against a wall (Noh)?
Q2. Rank R1-R5 under the standing requirements. For the first-ranked route give the rule precisely enough to
    implement.
Q3. If R1: can the merge and split criteria be free of tuned constants (for example topological: a generator outside
    its own cell; a cell that contains no generator / more than one; or dynamical: the pair's own time scale against
    the local tick), and can the operation be exactly conservative in mass, momentum, total energy and (for a split)
    not create entropy sign problems? What are the 1D and 3D forms of the same rule? How does it sit inside local
    ticks (patch membership, held cells, the energy remainders)? Would it change the standard tests (Sod, Noh, Sedov,
    KH, RT, Gresho, Kepler disc) where no generators collapse, i.e. is it inert there by construction?
Q4. The single most discriminating experiment, and any cheap diagnostic that separates "representation" from
    "dynamics" (for example an inviscid free-slip stagnation flow, a resolution pair, removing the six wall
    generators by hand in a restart).
Q5. Anything in the attached excerpts (contact, drift, weight closure) that is wrong or inconsistent and bears on
    this, beyond what reply 8 listed.

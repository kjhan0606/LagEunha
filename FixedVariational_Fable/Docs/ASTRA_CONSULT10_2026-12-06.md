# Tenth consultation: are there too many patches? An Occam review of the dynamic variational solver (2026-12-06)

Work tree `/gpfs/<user>/LagForce/FixedVariational_Fable_20261125_v1`. Read-only review for Astra.

The project lead asked today: **"Are there not too many patches? Ask Astra's opinion."** ("Patch" in both senses: special
mechanisms added to make tests work, and the variants of the local-tick patches.) The standing requirements are
unchanged: one physics / algorithm for 1D, 2D, 3D and every standard test; self-consistent; Occam (is each piece
physically justified AND necessary?); no per-test patch, no tuned constant; exact total-energy conservation;
generators are the particles; local closures only; 50-100 microseconds per generator per step; results comparable to
the Riemann reference.

## 1. What the default algorithm consists of today (our own grouping; the switch names are in sections A-D of the context)

Base (few would call these patches): Laguerre cells of fixed mass, generators = particles, kick-drift-kick, pressure
force = transpose of the volume derivative, exact energy ledger.

Layer 1 — weights: local closure of the weight equation, 8 damped-Jacobi sweeps (`WEIGHT_LOCAL=8`), with pair
impedances in the weight equation (`WEIGHT_PAIR_IMPEDANCE`), geometric factor d/h on the face impedance
(`VOLUME_MATCH=2`), metric split into a geometric matrix K and an impedance matrix S (`METRIC_SPLIT=2`), geometric
metric of the kinematic fit (`KIN_GEOM`), slip heat defined as the slip work (`HEAT_EXACT`). Ownership bound
effectively off (`OWNERSHIP_SCALE=1e9`), with a "stage-discrete ownership contact" switch still on in 2D only
(`CONTACT_DISCRETE`).

Layer 2 — pair viscosity: Hugoniot impedance pair law, symmetric form (`AV_SYMMETRIC`), pair signal speed
(`AV_PAIR_SIGNAL`), impedance split of the heat (`AV_IMPEDANCE_SPLIT`), closing speed from a least-squares gradient
fit with weights A/d and the held-out deficit (`AV_FIT`, `AV_NATIVE_FLOOR=0`, `AV_STRAIN_SWITCH=0`), and since
2026-12-03 the head-on repulsion "squeeze 2": closing speed multiplied by max(1, chord/distance), only the excess
applied, locally implicit (`AV_SQUEEZE=2`).

Layer 3 — step control: bounds from the face Hessian and impedance (`FACE_BOUND_HESSIAN`, `AV_BOUND_IMPEDANCE`,
`BOUND_COUPLED`), no CFL retry (`NO_CFL_RETRY`), pair block (`PAIR_BLOCK`), and **local ticks**: macro step H, 2^6 ticks,
patch = seed cells whose bound is below H plus 3 rings, 2 guard rings, held cells, slow part = whole minus patch held
over H, energy / momentum remainders booked to the held cells, reject rule (`BLOCK_KDK=6`, `BLOCK_REGION=3`,
`BLOCK_REJECT=1`). Variants that exist as switches: pair-only patches (2D only; seeds only, no rings, slow part forced
on), lazy replay of held cells, reach limits, lone-seed rule and failed-build fallback (these two differ between 1D,
2D and 3D; 1D has no patch operator and no slow part).

Layer 4 — bodies and physical diffusion (cylinder only): polygon clip, generator contact rule (mirror + remove the
normal velocity), no-slip image, LS-gradient viscous stress with exact transpose, conduction. The two diffusion caps
of v193-v197 were removed from the default today (your reply 8; runs without them pass where the capped run collapsed).

Layer 5 — implementation: vertex-ball cell search, OpenMP with serial summation order, MPI distributed runner (off).

Number of distinct environment switches the code reads: 1D 46, 2D library 107, 2D host 131, 3D 76 (section C). 26 are
set by the 2D defaults table. Most of the rest are abandoned experiments or diagnostics that still sit in the hot
files.

## 2. Evidence on necessity that we have

- Regression of the current default (section E): all nine 2D families comparable to the Riemann runs.
- Tick depth 8 instead of 6: identical in six of nine families, 0.03-0.08 % elsewhere — the depth is not a sensitive
  constant.
- Squeeze 2 was adopted because close pairs stalled the 2D Riemann problem; KIN_GEOM changed Noh / Sedov / late KH by
  small amounts both ways; HEAT_EXACT fixed a coincident-pair abort in KH 256.
- Pair-only patches: 3x faster on the viscous cylinder, energy remainders 1e-8..1e-5 of the guard energy against
  1e-11..1e-9 for ring patches; with them KH 256 on 4 MPI ranks has no patch that straddles ranks.
- The project lead decided today: implement pair patches consistently in 1D / 2D / 3D; bring Noh 2D and Sedov 2D
  (182 and 297 core-microseconds per generator per step; small meshes of 4096 and 16384 cells, 8 threads) below 100.

## 3. Questions

Q1. Is the lead's worry justified? Which of the layers / switches above look like accumulated patches rather than
    parts of one derivable algorithm? Name the ones you would challenge first and why (duplicate purpose, compensating
    one another, tuned integer such as 8 sweeps / 3 rings / 2 guards / 2^6 ticks, 2D-only, on in one dimension only).
Q2. Propose the **minimal** algorithm you would defend under Occam: which pieces must stay, which can be merged into
    one rule, which should be removed. In particular: (a) the five weight switches of layer 1 — is there one statement
    of the weight equation that contains them; (b) the six viscosity switches — is squeeze 2 a patch on top of a pair
    law that should have contained it; (c) local ticks — should there be ONE patch rule (ring or pair), and is the
    pair-only patch the simpler, more defensible one, given that we are about to port it to 1D and 3D; (d) the
    reject / lone-seed / fallback rules.
Q3. An ablation plan: the order in which to switch pieces off (one at a time, nine 2D families + 1D suite + 3D
    Sedov / Noh, scored against the Riemann references) that tells most with the fewest runs; and the criterion for
    "not needed" that is not itself a tuned threshold.
Q4. Code hygiene: ~130 switches in the 2D host. Would you remove the dead ones now (before the 1D / 3D port of the pair
    patch) or after? Any risk to bit-identity or to the audit trail that we should guard against?
Q5. The speed request (small 2D meshes above 100 core-microseconds): is that better attacked by removing mechanisms
    (which?) than by more optimisation?

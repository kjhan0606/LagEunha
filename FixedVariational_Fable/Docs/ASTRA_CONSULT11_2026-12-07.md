# Eleventh consultation: how do other Lagrangian codes keep particles / mesh generators off a wall? (2026-12-07)

Work tree `/gpfs/<user>/LagForce/FixedVariational_Fable_20261125_v1`; chronological log `runs/JOBS.txt`.
Read-only. This is mainly a LITERATURE / CODE SURVEY question; use web search if you have it, otherwise your knowledge,
and mark clearly what you verified against a source and what you recall.

Standing requirements (unchanged): one physics / algorithm for 1D, 2D, 3D and every test; self-consistent; Occam;
physically justified, no per-test patch, no tuned constant if avoidable; exact total-energy conservation; generators are the
particles (no steering of generators towards centroids unless the project lead decides otherwise); local closures only;
50-100 microseconds per generator per step.

## 1. Our situation (short)

Fixed-mass Laguerre (power-diagram) cells; the generator of a cell moves with the cell velocity; the dynamic variational (DV)
operator: force = -dE_thermal/dx at fixed power weights, power weights W evolve by a local rate equation, a pair viscosity
with a "squeeze" term (head-on repulsion: the closing speed of a pair is multiplied by F = max(1, l/d), l = mean chord of the
two cells along the face normal, d = generator distance; locally implicit). A solid body (a 128-gon "cylinder") is subtracted
from the cells; a solid facet carries pressure and a mirrored pair viscosity (image of the cell across the facet), and a
generator that drifts into the solid is put back on the fluid side and its inward normal velocity removed (inelastic; the
kinetic energy goes into the heat of the cell).

Failure: Re 20 flow past the cylinder (Mach 0.3, no-slip wall, viscosity explicit). In the front stagnation zone several
generators drift onto the wall at one point (gap to the wall < 0.02 of the cell size), their cells are far from them, faces
become degenerate, the step collapses; the run fails at t = 10.77. The same mechanism as two generators of a shear layer
sticking together (pairs).

What we tried (all default-off switches):
- elastic contact (normal velocity reflected instead of removed when the generator crosses the facet): fails earlier (10.70);
- head-on repulsion against the mirror image across a solid facet (the squeeze term above, now also on solid facets): from
  t = 0 the stagnation gathering comes EARLIER (t ~ 3: five generators within 0.004 cell sizes of the wall at the front
  stagnation point, a pair at 6.5e-5 cell sizes);
- an ownership bound |W_i - W_j|/d^2 <= k with Lagrange multipliers: stiff (multiplier runaway), withdrawn;
- merging of generators closer than 0.05 of a cell size (mass, momentum summed; relative kinetic energy -> heat; merged
  weight and position fitted to keep the outer faces): passes t = 10.77 and t = 14, but bursts of rejected steps from single
  wall cells;
- running now: reflection of the normal velocity when a generator comes within f sqrt(V) of the wall (f = 0.1, 0.25),
  without displacement (elastic, impulse booked on the wall).

## 2. Questions

Q1. Survey: how do Lagrangian particle and moving-mesh codes prevent particles / mesh generators from approaching or
    sticking to solid walls, in particular no-slip walls with viscosity and stagnation points? Cover at least:
    - SPH: repulsive boundary forces (Monaghan 1994 Lennard-Jones type; Monaghan & Kajtar 2009), mirror / ghost particles,
      fixed and dynamic boundary particles (Morris et al. 1997; Crespo et al. 2007; Adami, Hu & Adams 2012), the treatment
      of no-slip walls and how energy / momentum are booked;
    - moving Voronoi meshes: AREPO (Springel 2010; mesh regularization near boundaries, reflective / no-slip boundaries via
      mirrored generators; Muñoz et al. 2013 viscous AREPO, flow past a cylinder), TESS, Shadowfax, RICH, Duffell's codes;
    - meshless / finite-mass codes: GIZMO MFM / MFV (Hopkins 2015) boundary treatment;
    - Lagrangian staggered / ALE codes (e.g. FLAG, BLAST, cell-centred Lagrangian schemes of Maire et al.): what they do at
      walls when the Lagrangian mesh degenerates (rezoning = ALE);
    - variational particle methods (Serrano & Español 2001; Hess & Springel 2010 "particle hydrodynamics with tessellation
      techniques") and power-diagram fluid methods (de Goes et al. 2015; Lévy; Gallouët & Mérigot) at boundaries.
    For each: the mechanism, whether it is a force (potential, conservative), an impulse (reflection), a geometric constraint,
    or remeshing / rezoning; how it is justified physically; how energy is conserved; known artefacts; references.

Q2. Which of these mechanisms would fit our constraints (one rule for 1D/2D/3D, every wall, exact energy, no per-test
    constant), and which would you recommend for the stagnation-point gathering? Is a distance-based elastic reflection
    (our current test) used anywhere, and with which distance?

Q3. Given that a wall gathering is the same phenomenon as pair sticking, is there a common mechanism in the literature
    that treats both (particle-particle and particle-wall) the same way?

Answer in English, concise, with references (authors, year, journal / arXiv id) and, where possible, the equation of the
mechanism. Order the recommendation by fit to our constraints.

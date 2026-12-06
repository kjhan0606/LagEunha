**Recommendation:** audit the material-volume and velocity-sampling contracts before adopting merge/split. The supplied evidence establishes severe loss of spatial support. It does **not** establish that density noise of the measured amplitude is unavoidable, or that remeshing is its simplest cure.

“Verified” below means visible in the supplied figures or algebraically established from the excerpts. Runtime measurements are accepted as reported; I have not independently reproduced them.

**Q1. The geometric diagnosis is persuasive; the causal diagnosis needs qualification.**

The actual-cell figure verifies that nearest-generator painting exaggerated—but did not create—the irregular density distribution. The reported statistics establish ordinary cell volumes alongside clustered sites, displaced cells, and progressively closer pairs. Those are serious representation problems.

However:

- **Particle clustering does not mathematically force density scatter.** With fixed particle masses and exactly preserved material volumes, initially uniform density stays uniform even on a badly distorted power diagram. Geometry can make the discretisation inaccurate or ill-conditioned without directly requiring density fluctuations.
- Comparing density with the eight nearest **generators** mixes quantities supported on different spatial regions when cells are displaced. Some measured “roughness” may therefore reflect a smooth density gradient sampled at inappropriate locations. Compare with reference **cell averages**, and use actual face neighbours for a complementary diagnostic.
- The six low-density wall cells could reflect volume-closure error, concentrated artificial heating followed by expansion, inaccurate spatial operators, or a combination. Their geometry alone does not distinguish these mechanisms. Examine pressure, specific internal energy, and heat deposited by each operator.

The proposed flow explanation is partly right. Material deformation can make a fixed set of particles increasingly unsuitable as spatial samples. But a smooth **no-slip** stagnation point is generally not the classical hyperbolic saddle at the wall. For a smooth, stationary, locally planar wall, no-slip and incompressibility imply normal velocity vanishes at least quadratically with wall distance. Approach can be algebraic; finite-time impact is not required.

A free-slip stagnation flow can also compress and stretch particle distributions, usually with a different residence-time structure. Thus free-slip does not guarantee good sampling. In 3D, compression in one direction and stretching in others creates the same general difficulty, with additional cell-shape modes.

In 1D there is no transverse stretching. Ordering prevents crossings, but does not guarantee that weighted cells contain their generators. Noh also contains physical compression and shock formation: stagnant post-shock fluid does not, by itself, require indefinite numerical pile-up at the wall. Do not transfer the cylinder explanation to Noh without evidence.

Finally, a generator outside its own power cell is **not intrinsically an invalid weighted tessellation**. It is an admissibility concern for this particular particle/cell interpretation, not a universal geometric error.

**Q2. Ranked routes**

1. **R5: establish material-volume and first-moment consistency; fix demonstrated failures.** This is the simplest unresolved explanation and preserves the intended physics.
2. **R1: conservative resampling, if consistent dynamics still leave inadequate spatial support.** This is the strongest representation remedy, but it introduces a numerical resolution policy and changes material identity.
3. **R4: accept a quantified limitation**, only after convergence against the Riemann reference and uncertainty in drag, pressure and density have been established.
4. **R2: repair contact consistency**, as a prerequisite rather than a mesh-quality cure. Elastic contact does not guarantee separation; tangentially ejecting no-slip particles would introduce artificial motion.
5. **R3: reposition cells through weights while preserving every volume.** Generally unavailable: the necessary weight freedom does not exist.

For the first-ranked route, the following **audit rule is precise enough to implement**:

1. At a synchronized accepted state, distinguish
   \[
   V_i^{g}=|C_i(x,W)|,\qquad
   \dot V_i^{g}
   =\partial_xV_i\cdot\dot x+\sum_jL_{ij}\dot W_j,
   \]
   from the material-volume rate intended by the evolution equations. Record their residual per cell and accumulated over time. Use actual clipped-cell geometry.
2. Evaluate the intended weight-equation right-hand side \(b\), the applied solution \(B_m b\), and
   \[
   r=b-LB_m b.
   \]
   Establish whether this residual enters the material-volume discrepancy, an intentional dissipative closure, or another equation. The header alone does not establish that mapping.
3. On the same distorted geometry, perform constant and affine patch tests using **exact cell averages**. For uniform density and affine velocity,
   \[
   \bar u_i=u(c_i),
   \]
   where \(c_i\) is the cell centroid; the point value at the generator is \(u(x_i)\). Test whichever contract the evolved velocity actually represents.
4. Require constant-state preservation, the intended affine consistency, and the discrete force/work identity together. Correct a failing operator and its transpose consistently. Do not reset volumes, replace velocities by centroid values, or compensate a structural error with heat.

This specifies the diagnostic gate. A safe production correction cannot be derived from the supplied header without the definitions of the volume equation, velocity variables and force transpose.

**Why the weight closure deserves this priority:** writing \(J=\operatorname{diag}(L)\), the supplied formula gives
\[
LB_m=I-\left(I-\tfrac12LJ^{-1}\right)^m.
\]
Consequently, finitely many sweeps generally leave a nonzero residual. Symmetry, positivity and the power identity do **not** imply exact satisfaction of a material-volume constraint. This is a verified algebraic distinction, not proof that the closure is implemented incorrectly.

**Q3. What merge/split can—and cannot—guarantee**

Conservation is straightforward at the state-transfer level. Choosing when and where to resample, while preserving a valid local power diagram, is the difficult part.

For an isolated merger without potential energy,
\[
M=m_i+m_j,\qquad P=p_i+p_j,\qquad E=E_i+E_j,
\]
\[
v'=P/M,\qquad
U'=E-\frac{|P|^2}{2M}
=U_i+U_j+\frac12\frac{m_im_j}{M}|v_i-v_j|^2.
\]
A natural new particle position is the mass barycentre. This is a merger placement, not continuous centroid steering. Reject it if it lies inside the solid or otherwise violates geometric admissibility.

For a homogeneous parent split into daughter volumes \(V_a\) satisfying \(\sum_aV_a=V\), set
\[
\alpha_a=V_a/V,\qquad
(m_a,p_a,U_a)=\alpha_a(m,p,U).
\]
All daughters have the parent velocity, density and specific internal energy. This conserves mass, momentum and total energy and preserves thermodynamic entropy.

These formulas are identical in 1D, 2D and 3D. Their qualifications matter:

- For an ordinary concave thermodynamic entropy, merging at additive volume with relative kinetic energy converted to heat is entropy nondecreasing. It is nevertheless **numerical mixing and dissipation**, not automatically justified physical viscosity.
- Giving daughters a velocity gradient increases resolved kinetic energy relative to identical velocities. Exact energy conservation then requires another reservoir to supply that energy, usually internal energy. Entropy preservation and positivity are no longer automatic.
- Barycentric merging generally removes relative orbital angular momentum. Heat does not store it. This matters for Kepler and vortex tests.
- With gravity, relocation changes potential energy; that difference belongs in the energy ledger.
- Tracer mass can be conserved by mass-weighted mixing. Individual material identity and unmixed tracer structure cannot both survive a merger. Preserve ancestry explicitly.

**Parameter-free triggers are possible, but are not uniquely physical.** Examples include loss of own-cell containment or a cell containing no generator. These avoid an adjustable distance fraction, but select a numerical admissibility convention. They may activate in legitimate graded meshes, miss very close pairs, or repeatedly retrigger. A pair-timescale/tick comparison depends on the scheduler and can disappear under timestep refinement.

Thus “no tuned constant” is achievable in a narrow algorithmic sense; “no numerical policy” is not.

A defensible experimental policy would use loss of own-cell containment as the trigger, deterministic IDs to resolve competing operations, and accept an operation only after checking the entire changed geometric support. It must not be advertised as a proven regularity guarantee.

**Weights are the obstacle to a complete local prescription.** Neither averaging weights nor assigning daughter mass fractions guarantees the desired new volumes. A merger can move neighbour faces and change their volumes. The old cell union is generally not one new power cell, and an arbitrary split is generally not the resulting global power partition.

Therefore a production design must explicitly provide either:

- a geometrically compatible topology operation with verified affected volumes; or
- conservative intersection remapping over every changed cell.

The latter is broader resampling and changes neighbouring material parcels too. Neither option has been specified in the supplied material. There is no demonstrated guarantee of a bounded local stencil, successful repair, or the requested cost.

For local ticks, the simplest safe rule is **topology changes only after an accepted synchronization point**:

- Bring participating and affected held states to the same physical time.
- Settle pending momentum/energy remainders before retiring IDs.
- Transfer synchronized conserved states, including potential-energy changes where applicable.
- Rebuild affected geometry, patches, predictors, cached rates and MPI ownership/halos.
- Use deterministic conflict resolution and a reproducible ledger reduction.

Do not merge half-step velocities and assume the accepted-step energy is preserved. Conservation should hold algebraically, with floating-point residuals explicitly accounted for.

Finally, remeshing is **not inert in standard tests merely because generators do not collide**. Own-cell containment can fail without collision. Inertness must follow from the actual trigger remaining false and must be measured.

**Q4. The single most discriminating experiment**

Run a **manufactured kinematic no-slip stagnation replay**, comparing the production local weight closure with a diagnostic volume-constrained reference, using identical prescribed generator trajectories.

In wall coordinates \(s>0\), \(y\), use
\[
u_s=-a s^2,\qquad u_y=2asy,\qquad a>0.
\]
It is divergence-free and satisfies no-slip at \(s=0\). Exact trajectories are
\[
s(t)=\frac{s_0}{1+as_0t},\qquad
y(t)=y_0(1+as_0t)^2.
\]
The map preserves area while producing increasingly anisotropic particle sampling. Use uniform initial density and fixed masses. Choose units so \(a=1\); it is not a fitted stabilisation parameter.

Compare actual geometric volumes, density error, closure residual and support degradation. The volume-constrained solve is a **diagnostic reference**, not a proposal for a global production solve.

Interpretation:

- If production volumes drift while the reference preserves them, the volume treatment is implicated directly.
- If both retain uniform density despite severe displacement, clustering alone is disproved as a sufficient cause of density scatter.
- Poor constant/affine operator reproduction on those same meshes identifies a representation-dependent discretisation error.

Cheap accompanying diagnostics are reference cell-average density error, polygon clearance, centroid-based field sampling, and cumulative heat by operator. Deleting six wall particles by hand conflates geometry, mass redistribution and heating, making it a weaker first experiment.

**Q5. Defects and inconsistencies to address first**

1. **Contact remains inconsistent in the supplied source.** It mirrors position but deletes inward normal velocity. The post-contact predictor also uses a different interval from the general predictor, and overwrites the held-cell thermal expression differently. These were identified in reply 8 and remain visible here. The log reports later changes, but their complete source is absent.

   Elastic arm D is not evidence against correctly implemented time-of-impact reflection: the log describes endpoint mirroring with reflected velocity. It does establish that the tested elastic variant did not prevent close approach.

2. **Do not equate the local weight map with an exact volume solve.** The residual above is generally nonzero. Whether this is a defect or intentional model behaviour requires the missing equations. Audit it before adding a second representation-changing mechanism.

3. **The multi-sweep heat claim needs care.** Positive \(l^TB_ml\) guarantees nonnegative total dissipation. It does not guarantee nonnegative individual terms \(l_i(B_ml)_i\). The explicitly nonnegative diagonal deposition formula applies to the one-sweep case.

4. **Negative listed wall gaps do not yet prove polygon penetration.** If they are measured against the circle, an inscribed regular 128-gon differs radially by up to
   \[
   0.5[1-\cos(\pi/128)]\simeq1.51\times10^{-4},
   \]
   comparable to the listed negative gaps. Use the actual polygon predicate.

For fixed generators and a connected, nondegenerate power diagram, prescribed cell volumes generally determine weights up to a common additive constant. That constant changes no cells. Consequently R3 has no general volume-preserving “centering gauge.”

The evidence supports conservative resampling as a possible eventual necessity. It does not yet justify treating it as the first fix, or claiming that one threshold-free local merge/split rule meets all the standing requirements.
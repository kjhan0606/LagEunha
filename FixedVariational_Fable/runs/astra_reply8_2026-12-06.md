**Recommendation:** correct the diffusion stability treatment and make wall contact consistent with the drift before adding another repulsive force. Use event-based elastic reflection as the parameter-free impermeability fallback, with no-slip enforced by viscous traction. Improve geometry robustness alongside this work. Neither reflection nor damping alone guarantees adequate generator separation.

“Verified” below means algebraically checked against the supplied source. Snapshot results are accepted as reported. The complete energy ledger, weight closure, `fv_cell_moments`, and selected runtime switches were not supplied.

**Q1. The proposed mechanism is plausible, but several claims need correction.**

The evidence supports repeated wall encounters, progressive generator clustering, normal cell volumes, and eventual failure of the geometry evaluation. It does **not** establish continuous residence exactly on one facet. Evidence D gives the failing pair polygon clearances of approximately \(8.1\times10^{-5}\), or \(0.0034\sqrt V\). Earlier snapshots show intermittent extremely small clearances.

For a sufficiently smooth velocity field satisfying impermeability, material trajectories cannot cross the wall in finite time: near-wall normal velocity vanishes at least linearly with clearance. Finite-time numerical contact therefore indicates a discrepancy between particle motion and the resolved wall velocity, finite-step crossing, or both. The excerpts do not establish whether the evolved velocity should be interpreted as a point value at the generator or a cell average. That distinction matters when generators lie far from their cell centroids.

**The contact rule is a verified inconsistency in the trajectory treatment.** It combines

> Contact L24: `*x=fma(-2*gap,n[0],*x);...`

with

> Contact L26: `if(vn<0){*vx-=vn*n[0];*vy-=vn*n[1];}`

Mirroring the overshoot is the endpoint construction for an elastic reflection during a straight drift. Deleting inward velocity is a perfectly inelastic impact. Together they do not represent either impact trajectory consistently. The rule leaves tangential velocity unchanged; it does not itself impose no-slip.

The kinetic loss is correctly returned as heat **for the half-step velocity used there**:

> Native L435–438: `before=...vh...`; `de=...vh...-before`; `Ust[i]-=de`.

However, the source also exposes a predictor/accounting issue:

> Native L422: `vpr=vh[i][d]+ah[i][d]*tau`

> Native L438: `cur[i].v[d]=vh[i][d]+.5*hf*ah[i][d]`

Contact changes `vh`, retains the acceleration predictor, and replaces `tau` by a different interval. The held-cell thermal expression at L424 also differs from the expression used after contact at L438. These are concrete inconsistencies to audit. **They do not, without the remaining ledger, prove an accepted-step energy error.** Contact impulse is not booked to a wall-reaction account in this excerpt, so reported drag also needs that check.

**“Cell volumes do not depend on separation” is too strong.** The power-plane equation is

> Cylinder geometry L79: `plane[k]=.5*(f->distance*f->distance+Wi-Wj)`.

Its location along the generator line contains \((W_i-W_j)/(2d)\). Volumes generally change with separation, direction, weights, and other neighbours. Equal weights with a fixed midpoint provide a special nearly neutral motion. The justified conclusion is narrower: **the supplied energy has no demonstrated divergent barrier against coincident generators.** Weight adjustment can preserve ordinary volumes while generator geometry deteriorates.

The origin of the tangential fluctuations remains unproved. Plausible contributors include contact/predictor inconsistency, pressure/closure sensitivity, facet changes, and under-resolved viscous integration. The excerpts establish a particularly important defect in the last of these.

**The diffusion caps are conservative rate modifications, not demonstrated implicit integrations.**

For conduction,

> Viscosity L129: `kf=lim?k0*x0/x:k0`

and for stress,

> L104–105: `phi[i]=...x1/(hz*M):1`; stresses and heating are multiplied by `phi[i]`.

But their limited contributions are then excluded:

> L152: `l=fmax(lam[i]-lv[i],lamc[i]-lbest[i])`.

Capping **each** face or stress contribution does not bound their **sum** on a shared cell. Thus the stability argument in header L25–26 and L35 is invalid as stated.

For example, eight equal-mass conduction links, each satisfying
\(hk(1/m+1/m)=1/2\), form a star with decay eigenvalue \(9/(4h)\). A forward Euler application is unstable despite every link satisfying the cap. The actual runner may use a different amplification function, but its stability must be checked against the assembled operator, including overlapping limited contributions.

This is the first source-supported defect to fix. Exact energy bookkeeping can coexist with unstable velocities or excessive numerical heating.

**Q2. Squeeze 2 is algebraically coherent damping, but it does not guarantee noncollision.**

For identical states, the implemented pair law is

> Original wall L55–59:  
> `bi=.25*(gamma+1)*delta*zj/(zi+zj)`  
> `return delta*(Zi/(Zi+Zj))*Zj;`

Therefore
\[
b=\frac{\gamma+1}{8}\delta,\qquad
q(\delta)=\frac{\rho\delta}{2}
\left(\sqrt{c^2+b^2}+b\right).
\]
Its limits are
\[
q\simeq \frac{\rho c\delta}{2},\qquad
q_{\rm strong}\simeq\frac{\rho(\gamma+1)}8\delta^2.
\]
These coefficients are consistent with the symmetric two-shock relation when \(\delta\) is the **full** closing jump. The optional L58 branch subtracts the acoustic contribution; it is not the same law. Positive impedance denominators are assumed.

The chord construction is dimensionally correct:

> L155–163: \(S_i=\sum_f A_f|n_f\cdot n|\),  
> `l=s[i].V/si+s[j].V/sj`; `return fmax(1.,l/f->distance)`.

For convex cells, \(2V/S\) is the mean chord in that direction. The assertion that every affine lattice gives \(\ell=d\) requires additional geometric assumptions; it is not a general identity.

The excess is implemented as advertised:

> L230: `double ds=active;`

> L233–234: `qf=vp_pair_q(ds*...); q0=vp_pair_q(ds,...);`  
> `vp_squeeze_excess=fmax(0.,qf-q0)`.

Crucially, `active` is filtered:

> L216–218: `fraction*closing` or reconstruction/`heldout_delta`.

Thus physical or numerical approach can receive little squeeze even when raw closing speed is appreciable.

The applied pressure is

> Face response L850:  
> `lam=...fmax(sq_l[i],sq_l[j])...`  
> `sc=1/(1+h*lam),q=sc*sq_x[idx]`.

This resembles frozen linear implicit damping, but its `lam` is a conservative estimate based on **raw** closing speed:

> L619: `F*(cbar+4*F*comp)-(cbar+4*comp)`.

It is not an implicit solution of the nonlinear relative-motion equation.

An illustrative verified limit makes the distinction clear. Take an isolated equal-mass, equal-state pair, full unfiltered closing speed \(u\), \(F\gg1\), and strong-shock asymptotics. Writing \(B=(\gamma+1)/8\),
\[
q_{\rm excess}\simeq B\rho F^2u^2,\qquad
\Lambda\simeq 8\rho A F^2u/m.
\]
When \(h\Lambda\gg1\), applying this rate over \(h\) reduces closing speed by approximately
\[
\frac{\Delta u}{u}
=\frac{2Ahq_{\rm applied}}{mu}
\simeq\frac{\gamma+1}{32}=0.075
\quad(\gamma=1.4).
\]
Filtering and other contributions to the row bound can reduce this further. This calculation concerns the rate application, not the complete KDK trajectory.

Accordingly, the comment that it can “stop the approach … within a tick” is not generally supported. There is also no geometric condition \(d^{n+1}>0\). Continued forcing, splitting, and drift can defeat the damping.

The force/heat pairing is correct at the rate level:

> L852: `force=-q*f->area*f->normal[t]`

> L857: `heat=sq_s[idx]*q*f->area*sq_c[idx]`.

Reciprocal equal-and-opposite forces and complementary heat shares give total heating \(qAu\). Reciprocal evaluation and the finite-step ledger remain unverified.

**Physical viscosity and conduction: correct identities, insufficient temporal justification.**

The LS gradient at viscosity L65–77 is affine-exact for point samples with a nonsingular fit. L79–81 implements the three-dimensional Stokes stress restricted to planar motion:
\[
V\tau=m\nu\left(G+G^T-\tfrac23\operatorname{tr}G\,I\right),
\]
\[
Q=2m\nu\,|\operatorname{dev}_3\operatorname{sym}G|^2\ge0.
\]
The \(2/3\) coefficient is appropriate for planar flow of a three-dimensional fluid; it should remain \(2/3\) in a consistent 1D reduction of that same material.

The no-slip image

> L68: `dv[0]=-2*s[i].v[0];...`

and doubled transpose reaction

> L121: `r[i].force[0]+=2*fx;...`

give the required wall contribution to
\(\sum_i v_i\cdot F_i+\sum_iQ_i=P_{\rm external}\).
Scaling both stress and its heating by the same nonnegative `phi` preserves this identity. It also changes the effective viscosity to \(\phi_i\nu\); energy conservation does not establish physical accuracy.

Conduction L128–133 correctly uses
\[
\kappa=\chi\bar\rho A/d,\qquad \dot U_i=\kappa(e_j-e_i),
\quad e=U/m,
\]
with antisymmetric internal transfers. The two directed half-fluxes give the intended full flux when reciprocal faces are present. No wall conduction is applied. The stated \(\chi=\gamma\nu/\mathrm{Pr}\) is consistent with this internal-energy diffusivity convention.

**Q3. Ranked routes**

1. **Integrate the actual local viscous/conductive operator, and repair contact consistently.** This best preserves the prescribed physics and particle identity. Use bounded local blocks or controlled substeps, retaining overlap-aware bounds. Transfer the actual discrete kinetic loss to heat; conduction transfers must be antisymmetric. The construction extends across dimensions. Accuracy and the timing target still require demonstration.

   For impermeability, replace the hybrid rule by time-of-impact **elastic** reflection:
   \[
   v^+=v^- -2(v^-\!\cdot n)n.
   \]
   Drift the remaining time after impact and refresh affected predictors/rates. The wall receives \(-m(v^+-v^-)\); particle kinetic energy is unchanged and a stationary wall does no work. No-slip remains a viscous condition. Use the same treatment at planar, polygonal, and polyhedral boundaries.

   This is a consistent fallback for unresolved crossings, **not a proof that clustering disappears**. Its impulse contribution should converge away if smooth wall kinematics are resolved.

2. **R4: robust geometry, as necessary infrastructure.** At positive separation, matching area does not certify valid higher moments. Geometry L109 combines two failure conditions:
   > `fv_cell_moments(g,2)||fabs(g->V/measure.volume-1)>1e-10`.

   The near-zero reported mismatch therefore does not identify why moments failed. Inspect the missing routine, polygon topology, and centred moment evaluation. Do not merely relax tolerances. Robust finite-separation geometry is needed even if contact improves.

3. **R1: conservative derefinement, if unresolved clustering persists.** This is a defensible representation change across dimensions, but not yet a complete prescription. For a merged pair,
   \[
   M=m_i+m_j,\quad v=p/M,\quad
   U_{\rm new}=U_i+U_j+\tfrac12\mu|v_i-v_j|^2.
   \]
   Mass-weighted tracer fractions preserve tracer mass. Weights are not conserved quantities: averaging them does not preserve the union volume or neighbours’ volumes. Geometry reconciliation, resolution loss, and possibly angular momentum require treatment. A conditioning/error criterion is preferable to an unexplained fraction of cell size; no unique physical merger threshold follows from these equations.

4. **R3: additional repulsion.** Lower priority. A wall-specific force violates the universal-method requirement; a universal spacing barrier adds constitutive behaviour with no supplied physical scale. First establish whether correctly integrated existing physics suffices.

5. **R5: centroid steering or springs.** Reject under the stated particle interpretation and previous decision. Conservative accounting alone would not supply the missing physical justification.

**Q4. The single most discriminating experiment**

Perform **one controlled \(t=10\) restart experiment with a \(2\times2\) design**: current versus event-based elastic contact, crossed with current diffusion caps versus accurately integrated local diffusion at unchanged \(\nu,\chi\). Use local step refinement or converged small-block integration as the diagnostic reference.

Record the failing pair’s polygon clearance, separation, raw/filtered closing speed, squeeze factor and attenuation, stress limiter, contact impulses, velocity increments by operator, and discrete energy transfers. Include contact reaction in drag.

The decisive distinction is:

- Improvement from diffusion integration identifies under-resolved damping or cap-induced noise.
- Improvement from contact replacement identifies wall trapping/predictor treatment.
- Continued collapse with converged dynamics identifies a representation problem requiring geometry work or conservative derefinement.

Passing \(t=10.4888\) alone is insufficient. The useful result is a converged pair trajectory and resolved flow, with balanced boundary momentum/energy accounts and no compensating heat burst.

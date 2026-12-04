# Direction review: close generator pairs

**Recommendation: develop D first—local integration of the actual stiff mode—with the existing viscosity retained.** Treat A as a separate numerical regularisation hypothesis. Do not adopt C or resume generator relocation on the present evidence.

“Verified” below means checked algebraically against the supplied excerpts. Reported run results were not independently reproduced. The closure Jacobian, full thermal-rate assembly and `coupled_frequency` implementation were not supplied, so their correctness remains unverified.

## Q1. Is the strain-driven interpretation correct?

**Plausible, but not established; “a speed-dependent force cannot stop it” is incorrect.**

For a freely approaching pair, let \(u=-\dot d>0\). If the weak squeeze produces
\[
\ddot d=Ccu/d,
\]
then
\[
u(d)=u_0+Cc\ln(d/d_0).
\]
It stops at a positive separation. Thus the memo’s logarithmic stopping argument is reasonable **if the viscosity receives the full closing speed**, the acoustic approximation applies and the implicit attenuation is negligible.

The source does not guarantee those conditions:

> `const double active=vp_av_compressive()? ... fraction ... *closing ... :heldout_delta(...);`

> `double ds=active;`

> `vp_squeeze_excess=fmax(0.,qf-q0);`

Squeeze 2 amplifies **filtered** approach, not necessarily \(u\). Reconstruction can remove smooth strain; the compression switch can suppress volume-preserving deformation. Its exact value requires the omitted switch/held-out implementations. Squeeze 3 explicitly subtracts resolved deformation.

Furthermore:

> `sc=1/(1+h*lam),q=sc*sq_x[idx];`

This attenuates the excess at finite tick size.

Even without filtering, \(u=sd\) gives \(Fu\approx s\ell\), so the weak squeezed pressure need not vanish as \(d\to0\). Vanishing relative kinetic energy alone does not prove failure.

What is true: **compression-only damping provides no restoring force once \(u=0\)**. It can arrest approach without reopening a pair. The observations support persistent close neighbours; they do not yet distinguish resolved strain, filtered-away damping, external forcing and discrete geometric feedback. Turning off opening viscosity weakens the deepest collapse in this sample but does not eliminate close pairs.

## Source checks: viscosity, chord and spring

### Pair viscosity

The source implements

> `bi=.25*(gamma+1)*delta*zj/(zi+zj)`

> `return delta*(Zi/(Zi+Zj))*Zj;`

For identical states,
\[
b=\frac{\gamma+1}{8}\delta,\qquad
q=\frac{\rho\delta}{2}\left(\sqrt{c^2+b^2}+b\right).
\]
Consequently,
\[
q=\frac{\rho c\delta}{2}
 +\frac{\rho(\gamma+1)\delta^2}{16}+O(\delta^3/c),
\qquad
q_{\rm strong}\sim\frac{\rho(\gamma+1)}8\delta^2.
\]

**The memo’s strong coefficient \(\rho(\gamma+1)\delta^2/2\) is four times the implemented coefficient.** It would correspond to using the half-jump as the velocity variable. This discrepancy is not, by itself, evidence that the implementation is wrong.

Dimensions are correct: \(b\) is velocity, \(Z\) impedance, \(q\) pressure, \(qA\) force and \(qAu\) power. The displayed impedance partition requires `zi+zj>0`; the exactly cold/cold case is undefined in these excerpts.

The `vp_av_hugoniot()` branch subtracts the acoustic harmonic-impedance contribution. That remainder is well defined for positive impedances, but is **not an exactly quadratic polynomial** over all Mach numbers.

### Squeeze factor

The code uses

> `si+=...area*fabs(...normal...);`

> `l=s[i].V/si+s[j].V/sj;`

> `return fmax(1.,l/f->distance);`

Writing \(S_i=\sum_f A_f|n_f\cdot n|\), each cell’s mean projected chord is \(2V_i/S_i\); the code takes the arithmetic mean of the two chords. This is dimensionally correct and extends naturally to all dimensions.

However, **\(\ell=d\) is conditional**, not a general identity for planar shocks or arbitrary affine lattices. In a nonuniform one-dimensional unweighted mesh,
\[
\ell=(d_{\rm left}+2d+d_{\rm right})/4,
\]
which need not equal \(d\).

The reported normal-force energy partner is consistent:

> `force=-q*f->area*f->normal[t]`

> `heat=sq_s[idx]*q*f->area*sq_c[idx]`

For reciprocal faces, equal pressure and complementary shares, the two heats sum to the lost mechanical power \(qAu\). The excerpt establishes the intended structure; reciprocity and the complete finite-step ledger are not fully shown.

The factor \(1/(1+h\Lambda)\) is a **frozen-coefficient damping approximation**, not an exact nonlinear implicit solve. Its units are correct, but the claimed row bound requires assumptions not proved by the excerpt.

### Mesh spring

The stated centroid variation,
\[
dc_i=V_i^{-1}\int_{\partial V_i}(r-c_i)\,dn\,dA,
\]
and the two gradient formulas are correct for fixed weights and straight moving faces. The \(A^3/12\) tangent term is the exact second moment of a centred line segment.

The implementation matches those formulas **assuming** `g->centroid`, `f->centroid` and `f->r` use the generator-relative coordinates implied by the comments. Their definitions were not supplied.

All displayed coefficients have units \(M/T^2\), so \(k|s|^2\) is energy and its gradient produces force. Modes 0 and 3 use the correct **2D** specialisation; their multidimensional forms require \(V^{2/D}\), not literal \(V\).

The lines

> `mf[i][0]-=k*gi[0]`

> `mh[i]+=k*(gi[0]*s[i].v[0]+...);`

give mechanical power \(-mh_i\). Its thermal partner must therefore be \(+mh_i\). The code’s `c[i].cov_work-=mh[i]` is consistent only if downstream thermal assembly applies that convention; that assembly is absent.

## Q2. Ranked routes

1. **D: integrate the stiff mode locally.** Best fit to Occam and particle identity: change temporal treatment before introducing additional material forces. One Jacobian/transpose construction can serve 1D/2D/3D, including cases where no rotational mode exists. Exact energy requires the partners described below. It should preserve Noh/Sedov and smooth shear only if splitting errors and artificial heating remain controlled. Local bounded-size blocks are compatible with the cost target; actual performance is unproved.

2. **A: quadratic compression regularisation, as an independent hypothesis.** Straightforward, local and dimension independent; exact energy is available through the existing pair-work partner. But the proposed spacing argument does not follow from the implemented force geometry. Applied to raw closing speed, it deliberately resists resolved strain and can affect Gresho, Kepler and KH. It also changes irregular shock layers in Noh/Sedov. The Hugoniot coefficient supplies an amplitude, **not a physical preferred generator spacing**.

3. **C/E: centroid force with revised accounting.** Conservation can be achieved, but a preferred cell shape introduces additional constitutive behaviour absent from ideal Euler flow. No supplied coefficient satisfies both tests, and none is selected uniquely by physical reasoning. Thermal scaling becomes especially intrusive at low Mach; neighbour-velocity scaling also responds to shear and rotation. Shock and shear neutrality are unestablished.

4. **B: generator relocation.** Reject under the standing requirements. The supplied report identifies an energy injection and retained closing velocity; the earlier failure reinforces this conclusion. A conservative remap would be a different algorithm and would reopen the “generators are particles” decision.

Develop **D plus ordinary viscosity**, without adding a spring simultaneously. Otherwise its benefit and errors cannot be identified.

## Q3. Can C avoid single-cell drain without stored energy?

It can redistribute the drain; it cannot remove its energetic cause.

For an antisymmetric decomposition \(F_{ij}=-F_{ji}\),
\[
\dot K_{\rm spring}=\sum_{i<j}F_{ij}\cdot(v_i-v_j).
\]
Assigning the negative of each pair power to the two thermal accounts conserves energy exactly and avoids charging all work to the originating cell. But springs can do positive mechanical work, so those accounts must sometimes cool. Redistribution guarantees neither positivity nor physical correctness.

The honest conservative interpretation is an explicit shape-energy contribution
\[
S=\sum_i k_i|c_i-x_i|^2.
\]
It need not be an independent state variable if calculable from the state. However, its **complete differential** must participate:
\[
\dot S=\sum_i\left[k_i\,\frac{d|s_i|^2}{dt}+|s_i|^2\dot k_i\right],
\]
including centroid changes through \(W\), coefficient changes and their closure pullbacks. Velocity-dependent coefficients require further care: their energy is not a simple position-only potential.

Missing these terms prevents the current force from being the gradient of the advertised evolving energy. It can permit nonzero work around state cycles. **It does not prove the reported sustained drain’s cause.** Regenerated offsets plus thermal-to-kinetic conversion and subsequent dissipation elsewhere already provide a plausible mechanism.

There is no source-supported recommendation for a spring coefficient.

## Q4. Is quadratic-only \(\ell/d\) repulsion justified?

It is algebraically possible. Define \(q_a\) as the acoustic law and \(q_H=q-q_a\). A precise proposal is
\[
q_{\rm new}=q_a+Fq_H,\qquad
\Delta q=(F-1)q_H,
\]
on compression only. Apply \(-A\Delta q\,n\) and its opposite, with total thermal partner \(A\Delta q\,u\). Do not confuse this with evaluating \(q_H(F\delta)\), which scales approximately as \(F^2\).

**The claimed finite spacing \(d_*\) is not established.** In the actual source geometry,
\[
F_{\rm pair}\sim A\rho u^2\,\ell/d,
\qquad
F_{\rm pair}/\mu\sim u^2/d
\]
for ordinary cell proportions. Thus one factor \(\ell/d\) does not yield the proposed \(n>0\) acceleration \(\sim u^2\ell^n/d^{n+1}\).

Even assuming that acceleration, a free-pair calculation gives
\[
u(d)=u_0\exp\!\left[-\frac{k}{n}
 \left((\ell/d)^n-(\ell/d_0)^n\right)\right].
\]
It suppresses approach without producing a finite-distance static equilibrium. Balancing against an assumed strain forcing gives a scale estimate, not a proof of stable spacing.

With raw \(u=sd\), quadratic-only pressure scales as \(\rho s^2\ell d\): it removes the acoustic \(c\)-scale penalty but still alters smooth strain. With a reconstruction residual, affine strain may generate no repulsion at all. Those are different algorithms.

Planar shocks remain unchanged **where \(F=1\)**, not merely because they are planar.

## Q5. What should D integrate?

The candidate is the large response of volume to relative generator motion through an off-centre face and the weight closure. It is often mainly transverse, associated with bisector rotation—not the normal approach damped by squeeze.

The memo’s \(\omega\sim cA/(Vd)\) is dimensionally incomplete. With dimensionless lever \(L\sim a/d\),
\[
\omega\sim(cA/V)|L|\sim c/d
\]
when the face offset \(a\) and \(V/A\) are cell-sized.

Use the **actual effective volume Jacobian after closure**. If locally
\[
\delta V_i=a_fq,\qquad \delta V_j=-a_fq,
\]
then the energy-consistent linear oscillator has
\[
\kappa_f=a_f^2(\Gamma_i+\Gamma_j),\quad
\Gamma_i=\gamma P_i/V_i,\quad
\omega_f^2=\kappa_f/\mu_f.
\]
The plan’s \(a_f=A|L|(1-\phi_f)\) needs verification against the implemented closure and transpose. Pressure-jump slip may additionally contain a first-order relaxation mode; it must not automatically be treated as this oscillator.

Two corrections to the plan:

- Its update uses canonical momentum \(p=\mu\dot q\); conserved quadratic energy is **\(p^2/(2\mu)+\kappa q^2/2\)**, not \(\mu p^2/2+\kappa q^2/2\).
- \(q\) must be a local displacement about a reference state, with the constant load/equilibrium shift retained. A rotating lever cannot define a globally fixed oscillator coordinate.

The required partner is
\[
F=J_{\rm eff}^{T}P,\qquad
\sum\dot U=-P^{T}J_{\rm eff}v,
\]
with nonlinear updates preserving the same work identity. Do not count the quadratic acoustic energy again on top of thermal energy.

Frozen local exact rotation or an energy-consistent implicit block is promising. But exact energy alone can hide excessive heating, as the supplied bound-removal test demonstrated. Retain geometric rotation/crossing and residual-mode bounds. Shared-cell modes require small connected blocks or retained explicit bounds; selecting one pair does not eliminate the others.

**Possible locally; not yet demonstrated to preserve resolved flow or achieve the timing target.**

## Q6. Single most discriminating experiment

**Replay an evolving neighbourhood of the actual wake pair against a fully resolved, fine-step reference.** Use identical boundary histories and boundary-work accounting. Compare the current method, D and a precisely defined quadratic-only A; include a separation sweep through the observed close-pair range.

Measure raw closing speed, filtered `active`, squeeze attenuation, transverse lever motion, volume/pressure oscillations, thermal transfer, resolved velocity error and work per physical time.

The decisive result is **D following the reference’s close-pair trajectory without heat bursts while its required step ceases to scale as \(d/c\)**. That would show that preventing proximity is unnecessary. Persistent geometric instability or an unavoidable rotation bound would instead expose the remaining problem. A route that merely opens the pair while changing the surrounding strain has not passed.
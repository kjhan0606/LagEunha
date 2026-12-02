# Second consultation: dynamic-weight variational solver, 2026-11-26 (evening)

Work tree `/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1`; action log `runs/JOBS.txt`.
Read-only review. This memo follows your reply `runs/astra_reply_2026-11-26.md`.

Notation as before: weight equation `D^T M D (w - w_kin) = D^T A J`, `(Dw)_f = (w_i - w_j)/(2d)`,
`M_f = A (z_i + z_j) * g_f`, `z = rho c`; `g_f = 1` is the acoustic (Godunov) law. "KVF" = no ownership bound
+ `g = d/sqrt(V)` ("vm") + A*d viscosity gradient fit.

## 1. What was done with your proposals

- Volume graph (`H = B diag(A/2d) B^T`, `K = B diag(A/Z) B^T`, `H p_eff = l`, `H(w-w_kin) = K p_eff`): implemented
  with the transposed reaction. 2D Gresho equal to KVF (L1 1.247 % with the fit, 2.104 % without), 2D Sedov fails
  in quality: pairs collapse in the shell (min pair distance 0.02 h), 187 cells above rho=4 (Riemann 128), sector
  scatter 5.2 % (KVF 2.0 %).
- Impedance-weighted face velocity instead of the arithmetic mean: 2D Sedov sector scatter 5.6 %. Rejected.
- "Replace containment by admissibility": tested as "no bound" in 1D (section 3).

## 2. Structure noticed today

With `r = Dw - t` the heat is `r^T M r`, `r = r_J/f + r_kin` (f = overall factor on M, `r_kin` = misfit of n
weights to ~3n face velocities, zero in 1D), and the cross term vanishes by the normal equations of the fit:
`heat = H_J / f + f * H_kin`. So one M is at once (1) the metric of the kinematic fit, (2) the slip of the pressure
jump (Riemann contact speed for g=1), (3) an impedance pressure and heat on the kinematic misfit.

## 3. Measurements (all with the NABS2 pair viscosity; 2D: 128^2, no bound + A*d fit unless noted)

### 3.1 Overall factor f on M

2D Sedov t=0.1, radial density L1 vs theory (Riemann reference 3.27 %, sector scatter 1.11 %):

| M | f=0.5 | f=1 | f=2 | f=4 | f=1000 |
|---|---|---|---|---|---|
| A Z f (no geometric factor) | - | 3.67 % (scatter 3.68 %) | 1.95 % (2.13 %) | 2.27 % (2.22 %, ring peak overshoots) | 2.85 % (noisy, peak cell density 9.5) |
| A Z f d/sqrt(V) | 5.16 % (weights run away) | 3.93 % (1.98 %) | 2.46 % (1.59 %) | 1.86 % (1.57 %) | - |
| A Z f d/chord | - | 3.28 % (2.08 %) | 1.96 % (1.70 %) | - | - |

The difference sits in the ring just outside the exact shock radius (r/R = 1.002, theory 2.10): Riemann 2.53,
f=1 2.61, f=2 2.24: the pressure-jump slip moves volume ahead of the front.

1D, nine standard cases, production ownership bound, density L1 for f = 0.5 / 1 / 2 / 4 / 16 / 1000:
sod .0064 .0058 .0056 .0054 .0055 .0066; blast .0386 .0367 .0366 .0375 STALL STALL; Noh .0063 .0059 .0056 .0056
.0060 .0061; Shu-Osher .0098 .0094 .0091 .0088 .0086 .0086; Lax .0054 .0047 .0044 .0042 .0043 .0054; double
rarefaction .0306 .0256 .0202 .0214 .0253 .0333; collision .0057 .0053 .0049 .0046 .0047 .0049.

2D Gresho (t=0.3 -> 0.6): with d/sqrt(V), f = 0.5/1/2: L1 1.228/1.234/1.238 %. Without any geometric factor:
f=1 2.159 %, f=2 2.242 % (pairs stay apart: min distance 0.29 h against 0.15 h).

### 3.2 Geometric factor

- `g = d/sqrt(V)`: needed by Gresho (1.23 % against 2.16 %), but in the compressed Sedov shell the radial faces have
  d/sqrt(V) ~ 0.5 and are softened: 3.93 % against 3.67 %.
- `g = d / mean chord`, chord of a cell along the face normal `l(n) = V / (1/2 sum_f' A_f' |n_f'.n|)`
  (`GFS_VAR_VOLUME_MATCH=2`): a compressed slab keeps g=1 on thin and long faces. 2D Sedov 3.28 %, scatter 2.08 %.
  2D Gresho at t=0.5: 1.123 % (d/sqrt(V) 1.051 %, no factor 1.576 %); final value in `runs/JOBS.txt`.
  Reading proposed: M_f = (rho A d) * (c / l_n) = mass of the face's dual volume times the acoustic rate of the
  cell across that face; equal to rho c A when the pair fills its cells.

### 3.3 Shock impedance (parameter-free)

`z_K = rho_K c_K * W(p*/p_K)`, W the exact Riemann wave mass-flux function (shock branch
sqrt(1 + (g+1)/(2g)(x-1)), rarefaction branch ((g-1)/2g)(1-x)/(1-x^((g-1)/2g))), `p_K` the reconstructed trace,
`p* = pbar + q` (mean trace + pair viscosity). 2D Sedov: no factor 3.67 -> 3.40 %; with chord 3.28 -> 3.01 %
(pressure 2.02 %, 121 cells above rho=4 against Riemann 128, scatter 2.32 %). 2D Gresho unchanged to four digits.
1D: blast .0367 -> .0335, Noh .0059 -> .0055, others within .0001, double rarefaction .0256 -> .0260.
Without q in p*: worse than acoustic (2D Sedov 4.10 %).

### 3.4 Ownership bound

- 1D with no bound: eight cases pass, Noh fails at t=0.0043: the first generator reaches the reflecting wall
  (x = 1e-18, u = -0.30) while its cell [0, 0.0030] has rho 1.65. In production the only active cuts in Noh are the
  two wall cells (support bound with the mirror image as third site, `W_0 - W_1 <= d_01 * 2 x_0`).
- "Wall-only" rule (bound kept for cuts whose third site is a wall image, free elsewhere): 1D 9/9 pass, Noh
  identical to production.
- 1D double rarefaction with no interior bound: density/velocity L1 .0197/.166 (production .0256/.163, Riemann
  .0255/.149); adding d/l scaling .0221/.184; adding the A*d fit .0210/.188; both .0304/.245. In the last one the
  two central generators collapse to d = 0.002 with equal velocity and sit 0.5 and 1.0 cell widths outside their
  own cells; with the bound the central generator stays exactly on its cell edge.
- 2D Gresho and Sedov, 3D Sedov/KH/Noh so far run without any active cut when the bound is relaxed; all of them
  are periodic.

### 3.5 Other

- The user's M(n,m) common face pressure `(1/2 - a)(P_i+P_j) + a (P_k+ + P_k-)`, a = 1/9: Gresho 1.81-1.85 %
  (KVF 1.23 %), Sedov fails at the first steps (2D and 3D). Stencil is not linear-exact on the sheared mesh
  (weighted centroid misses the face centroid by 0.157 h rms) and the end-cell term breaks positivity. Rejected.
- 3D KH 128x128x32 mode amplitude: Riemann / production / KVF at t=0.5: .01036 / .01040 / .01035; production at
  t=0.95: .03836 against .03883.

## 4. Questions

1. Factor f. The acoustic value f=1 reproduces the Godunov contact speed and its heat `A J^2/Z` (second order in
   J; a real weak wave dissipates at third order). f ~ 2 is better in every 1D case and in 2D Sedov, f >= 16
   stalls the 1D blast, no slip (f -> infinity) is noisy. Is there a derivation that fixes a value other than 1
   (time centring, the jump of limited reconstructions, the fact that the pair viscosity already dissipates the
   velocity jump)? Or is f a free numerical-dissipation coefficient, to be left at 1?
2. Geometric factor. Given the three roles of M, is `g = d / l_n` defensible, and can it be derived (for instance
   as the regularisation that keeps `M t` bounded when the bisector of a close pair turns at rate dv/d, the same
   argument as the A*d viscosity fit)? Can the fit metric and the slip impedance be separated without losing
   `heat >= 0`?
3. Ownership. Is "bound only where the third site is a wall image" a principled admissibility condition
   (non-penetration of a symmetry plane)? What should stop a co-moving pair from collapsing when M -> 0 with d
   (1D double rarefaction)? A parameter-free condition is wanted.
4. Shock impedance with `p* = pbar + q`: any objection (consistency with the heat split, with the kinetic
   transpose, with the stability bounds)?
5. Anything in these numbers that points to an error in the formulation rather than a choice of closure.

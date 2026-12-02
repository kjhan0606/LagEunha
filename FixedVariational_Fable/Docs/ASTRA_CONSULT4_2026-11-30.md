# Astra consultation 4 (2026-11-30): (A) the dynamic Riemann operator fails on the 2D Riemann problem at 256 per unit; (B) the variational Noh problem trails the Riemann operator in 2D and 3D; (C) the Noh / Gresho / Sedov trade-off

Requested by the project lead. Read-only consultation: do not edit files, do not run anything. All material is in
the <stdin> block (this memo first, then source excerpts, run logs and the laboratory log). Tree:
/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1; the archived Riemann operator belongs to the read-only main
tree /gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1.

The lead's standing requirements: one physics / algorithm for 1D, 2D, 3D and all standard tests; self-consistent;
Occam; every change physically justified, never a per-test patch; exact energy conservation; no global iterative
solve in production; 50-100 microseconds per generator and step; final variational results comparable to the
Riemann-operator results.

## 0. State of the variational solver today (adopted default, compiled into 1D p33 / 2D v143 / 3D solver_cd63a)
Dynamic variational operator on a Lagrangian Laguerre mesh; weight rates from the local fit
  sum_f M_f (w_f - ubar_f - A_f J_f / M_f)^2,  M_f = A_f (Z_i + Z_j) d_f / lbar_f (kinematic part),
pressure-jump part with M_S = A_f (Z_i + Z_j) (metric split); 8 damped Jacobi sweeps; pair viscosity; KDK macro steps
with local ticks (patch of the cells whose limit is short + guard rings, slow part, remainders to the held patch
cells); a macro step is repeated with half the steps if a limit measured at a tick shows that a cell used more than
half of its linear stability limit. Today a bug was fixed: 2D patch evaluations used the entropy instead of the thermal
energy (gfs_var_set_extensive was missing on the patch workspace); all 2D results were recomputed; the hand-set caps
of the macro step were removed (cap = output interval).

Variational vs Riemann operator (manuscript measures): Sod 0.47 / 0.69 %, blast 2.82 / 5.00, Noh wall (1D) 0.53 / 0.40;
Gresho t=1.2 2.38 / 2.39 %, t=3 4.62 / 3.99; KH difference at t=2.5 3.4 %; RT t=3 1.28 %, t=4 10.1 %;
2D Sedov radial rho / P 2.06, 2.51 / 3.27, 1.95 %; cylinder near-field difference 1.85 / 2.40 % at t=3.5;
2D Riemann problem 3 (128 per unit) 0.86 / 0.75 % against Eulerian 800^2; problem 12 0.53 / 0.51 %; Kepler L1(v)
2.3e-7 / 1.55e-7; 3D Sedov lattice t=0.024 0.27 / 0.25; **2D Noh 8.53 / 5.83 %; 3D Noh plateau 48.0 / 68.5 (exact 64)**.

## A. The dynamic Riemann operator at 256 per unit on the 2D Riemann problem
Problem: Lax-Liu configuration 3 (gamma 1.4; states (rho,u,v,p): (1.5,0,0,1.5), (0.5323,1.206,0,0.3),
(0.138,1.206,1.206,0.029), (0.5323,0,1.206,0.3)) in a periodic box of side 3 with the unit square at the centre;
the jump at the periodic seam is replaced by a smooth blend (--ramp 0.25); run in the unit box (lengths and times
divided by 3; end time 0.1 = 0.3 of the standard problem). IC built by analysis/ic2d.py, 768^2 = 589,824 cells
(256 per unit length of the standard square). The same IC at 128 per unit (384^2) runs to the end with the archived
binary: 2251 steps, 691 repeated attempts, dt 2e-5 .. 8e-5, smallest cell volume 6.3e-6 -> 5.4e-7.

Archived binary: main tree Research/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/
common_gresho128_20261109_v1/native.exe (built 2026-11-09) with the environment t0002/environment.json of the
manuscript's Gresho run (dynamic Riemann operator, GPU tessellation, sparse volume solve), launched by
runs/riemann_run2d.py (excerpt below).

Attempt 1 (H100, --dt 4e-5): stopped at t=0.0077 (box units) after 324 steps, 18 s per step, 75 steps with retries,
dt fallen to ~1e-5. Attempt 2 (RTX 5000 Ada, --dt 1e-5): 547 accepted steps, 8 s per step, no retry until t=0.0054,
then [MATERIAL_TRACE_FAIL] phase=csr repeatedly, the step halved 11 times down to 2.4e-9, abort 99 at t=0.00546.
Smallest cell volume: 1.67e-6 at t=0, 5.1e-7 at 6e-4, 1.8e-7 at 2e-3, 1.6e-7 from 3e-3 on (a factor 10 in the first
0.002). Edge count 3538944 = 6 per cell until the failing step, 3538940 in the last attempts. The csr phase is the
assembly of the shared-face trace (gfs_material_trace_csr2d.h, source of a later main-tree version included below; the
exact source of the 11-09 binary is not identified). failed.bin.raw.txt of attempt 1 lists cells with distance ~0.0056
and a last column falling from 1.2e-7 to 3e-8 (first lines included).

Questions A:
A1. What is the most likely cause of the csr-phase failure at 256 per unit (it does not occur at 128)? A topological
    event (face appearing / vanishing, edge count changes from 6 n to 6 n - 4), a degenerate edge (zero distance /
    area), the near-vacuum quadrant, the smooth seam, the GPU tessellation, or numerical scaling with resolution?
A2. Is there a way to obtain a Riemann-operator solution at 256 per unit without changing the archived binary
    (environment switches, initial step, IC variant), and if the binary must change, what minimal change and why?
A3. Is it scientifically acceptable to report that the Riemann operator does not complete this problem at 256 per
    unit while the variational one does (0.58 % / 2.31 % against the Eulerian 1600^2 reference; Eulerian 348^2 with
    the same number of cells 0.58 / 2.43 %)?

## B. Noh: the variational operator trails the Riemann operator in 2D and 3D
2D: 64^2 cells, cold Noh (gamma 5/3, unit inflow), t=0.6, prescribed cold inflow with fixed weights outside the 2608
evolved cells. Density L1 for r<0.36: variational 8.53 %, Riemann 5.83 %. Post-shock mean 15.29 / 15.50 (exact 16),
rms scatter 1.345 / 0.910, centre (r<0.025) 12.5 / 14.5, pre-shock L1 0.0115 / 0.0003, shock radius 0.21 (exact
0.20). Pre-shock: evolved variational cells deviate 1.9-3.4 % from 1+t/r, prescribed fixed-weight cells 0.1-0.3 %.
Before the metric split (pressure-jump slip also with d/lbar): 6.9 %. 1D Noh (wall) is fine: 0.53 / 0.40 %.
3D: 64^3 Noh in a cube of side 6, plateau density 48.0 / 55.1 / 57.9 at t=0.5 / 0.75 / 1.0 (exact 64; moving-mesh
HLLC 68.5 at 0.5), L1 0.090 / 0.165 / 0.248; insensitive to the split (47.2 without).

Variants tried today on 2D Noh (each also on Gresho t=0.6 and 2D Sedov where noted):
| variant | Noh | Gresho t=0.6 | Sedov rho / P |
|---|---|---|---|
| adopted (d/lbar in the fit, kappa = 1) | 8.53 | 1.55 | 2.06 / 2.51 |
| no d/lbar | 7.34 | 2.19 (t=1.2: 3.46) | 2.11 / 2.54 |
| d/lbar only where < 1 | 7.46 | 2.06 | |
| d/lbar only where > 1 | 8.11 | 1.65 | |
| impedance-weighted contact speed + head-on repulsion | 7.61 | 1.55 (t=3 5.07 vs 4.62) | 2.07 / 2.43 (KH: one cell rho 8.5) |
| kappa = 0.5 (gradient terms of the trace target halved = cubic Hermite midpoint) | 6.51 | 1.77 | 2.77 / 3.04 |
| kappa = 0 (generator mean) | 6.32 | 2.35 | |
| kappa = 1.5 | | 1.63 | |
| metric split off | 6.83 | | (2D Riemann problem stalls) |
| 32 Jacobi sweeps | 8.27 (pre-shock .0186) | | |
| 2 Jacobi sweeps | 8.75 (pre-shock .0064, scatter 1.90) | | |
More sweeps make the Noh pre-shock error LARGER: the exact fit distorts the volumes of the cold converging gas; error
~ (h/r)^2 ~ 2 % at r=0.25. The mean of the two linear traces doubles the curvature term d^2/8 u'' of the true midpoint
value. Gresho has an optimum near kappa = 1 (not monotone: not pure damping).
The impedance-weighted contact speed alone fails the 1D double fan: two generators at the edge of the near-vacuum
centre collide (distance 1.7e-8, |dW|/d^2 = 1.9e6); the power identity holds at every evaluation (checked at run time).

Questions B:
B1. What is the root cause of the 2D Noh loss (8.5 against 5.8 %) and of the low 3D plateau (48 against 64)? Are they
    the same mechanism (pre-shock volume distortion by the weight fit in converging flow; shock heating / pair viscosity
    in the converging geometry; the prescribed boundary; the central deficit)?
B2. Why is 1D Noh fine while 2D/3D are not (1D has no d/lbar and an exact per-edge fit)?
B3. Which experiment would separate the pre-shock volume error from the post-shock heating error in 2D and 3D?

## C. The trade-off ("balloon effect") and a single rule
How can the behaviour Noh wants (kappa towards 0..0.5, no stiffening of far pairs) be separated from what Gresho and
Sedov want (kappa ~ 1, stiffening) in ONE physically justified rule, identical in 1D/2D/3D, without test-specific
switches or tuned constants, with exact energy conservation (exact transpose), local, at 50-100 us per cell and step?
What physical quantity distinguishes the cold converging pre-shock flow from the vortex and the blast shell, and is
there a formulation (quadratic reconstruction, face average instead of the centroid value, a volume-consistent
target, a different metric, a compressive / shear split of the target, ...) that gives the right behaviour in all
three without a switch? Be concrete (formula, where it enters, transpose), rank the candidates, and name the single
experiment that would discriminate between them. (The same question C was put to a Fable agent today.)

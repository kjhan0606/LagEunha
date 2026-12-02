# src2d — flattened 2D dynamic-variational build (native.exe + libpressure_variational.so)

`$C` = `/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1` (read-only source tree)
`$CN` = `$C/Research/VariationalGeometricSupport_20261122_v1/orbit/forest_kinetic_bins/certified_native`

## 1. Which build this is

The newest 2D dynamic-variational pair, i.e. what the latest from-IC Gresho run loaded:

| artifact | original | sha256 |
|---|---|---|
| operator `.so` (LD_PRELOAD) | `$CN/pressure_work_3d/rt2d-contact-cost/runs/sedov_full_heldout_viscosity_outer_evolve/instrumented/build/libpressure_variational.so` | `18ff1563aa95adce…` |
| host `native.exe` | `$CN/gresho/build/native.exe` | `5615dc8384469979…` |

The original launchers (`VariationalSharedFaceEvolution_20261120_v1/branch.py` for Gresho, `rt2d-contact-cost/compare_forward_support_sedov.py:main` for KH/Sedov) run the `.so` through
`LD_PRELOAD`. In these runs the `.so` replaces the library that `native.exe` was linked against (`$CN/build/libpressure_variational.so`, 617efa3b; 18ff1563 exports every symbol of it, plus 2).

Runs that used these originals:
* `$CN/gresho/runs/heldout_gresho_from_ic/runs/evolution` (Nov 25 02:58–04:42): Gresho 128², t = 0 → 0.6, 5615dc + 18ff1563. Score at t=0.6:
  velocity L1 0.0300 (archived variational 0.0363, Riemann 0.0166), dE/E ≈ 4e-17.
* `$CN/pressure_work_3d/rt2d-contact-cost/runs/sedov_full_heldout_viscosity_outer_evolve` (Sedov 2D glass, t = 0 → 0.1) and
  `…/runs/kh-heldout-from-ic-479102` (KH Re=1e5, t = 0 → 0.5). Both use 18ff1563 with host `da975ce9…` = `orbit/bounded/build/native.exe`
  (`orbit/reflected/build/native.exe` is a copy of it).
* Every `$CN/gresho/runs/*` since Nov 23 uses host 5615dc. Those runs pair it with older or variant libraries.

`da975ce9` and `5615dc83` come from the same host recipe. The only difference is the gresho patch (§2), and both produce identical KH output (§4).
So the host built here (5615dc-equivalent) covers gresho, kh, sedov2d and rt.

## 2. Flattened build chain

Operator (`lib2d/`) = the materialized tree `…/sedov_full_heldout_viscosity_outer_evolve/instrumented/` (src/, workspace.c, clearance.h, screen.h, support_tree.h, support-cuts.txt, registry-reference.json). It was produced by:
1. `$CN` (certified_native) → `boundary_activation` → `boundary_activation/checked_refinement` → `pressure_work_3d/rt2d-contact-cost/{tree, checked_tree, checked_tree_restore}`.
   These intermediate steps are named after the scripts and were not replayed individually.
2. `build_late_rt_solve_variants.py`: `checked_tree_restore` + `checked_tree_sparse_rhs/src/response_factor.h` → `checked_tree_late_rt_solve_variants`. That build's `build/command.json` is the compile recipe.
3. `profile_late_rt_contact.build_profile` + `compare_forward_support_sedov.inject_switchable_predictor` → `runs/sedov_forward_support_pair/instrumented`. This step adds the contact instrumentation and the support predictor, gated by `getenv("LAG_FORWARD_SUPPORT_TEST")`.
4. `run_sedov_heldout_viscosity.py --evolve --from-ic` copies that tree and applies `gresho/audit_heldout_viscosity.instrument(fast=True)`. That function adds `src/heldout_viscosity.inc` and `src/gfs_velocity_fit.h` (from `pressure_work_3d/common_noh_interface_exclusion_audit`) and patches `src/original_wall.inc`.
   It then compiles with command.json plus `-DGFS_HELDOUT_FAST_TEST -DGFS_HELDOUT_EVOLVE -DGFS_HELDOUT_OUTER_TEST`. With `GFS_HELDOUT_EVOLVE`, the held-out AV compression replaces the native one in `vp_cyl_pair_viscosity`.

   Compared with `boundary_activation/src`, these files differ: cache.h, contact.inc, operator.c, original_wall.inc, response_factor.h, shared_graph.inc. These are new: heldout_viscosity.inc, gfs_velocity_fit.h.

Files outside the tree that the operator includes are copied to `lib2d/ext/`:
* `certified_native/{native_geometry.c,certified.h}`
* `face_difference/path_obstacle.inc`
* `VariationalCylinderFaceResponse_20261120_v1/source/vp_box_{cuda.h,geometry.inc,solver.inc}`. This directory goes on the `-I` path in the same position as the original source dir.

Two absolute `#include` lines now point to the copies (operator.c:7, shared_graph.inc:141).

Host (`host/Exam/`) = `$CN/gresho/host/Exam` (built by `gresho/build.py`) = `orbit/bounded/host/Exam` (from `orbit/build_boundary.py`, which applies the boundary patches to `orbit/periodic`) plus one patch: `gresho` is admitted to the IC gate.
* 7 real files: exam.c, gfs_material_ssprk2_native.inc, gfs_variational_pressure_native.inc, gfs_variational_pressure_cylinder_native.inc, ../gfs_variational_pressure2d.h, Cylinder/{cylinder.c,material_boundary.inc}.
* 241 symlinks into the main tree `$C/Exam`, kept as symlinks. To edit one of them, replace the link with a copy.
* `material_work/thermal.h` is copied to `host/ext/material_work/`. The include on line 1 of gfs_variational_pressure_native.inc is repointed to it.
* Compile recipe: `VariationalCylinderFaceResponse_20261120_v1/build/commands.json[3:]`, plus `-DGFS_MATERIAL_PHYSICAL_DIFFUSION`, `libkh.a` and `diffusion_runtime.o`.
  The prebuilt `libexam.a`, `libcyl.a`, `libkh.a` and `diffusion_runtime.o` come from `orbit/bounded/build` (unchanged since Nov 22). `ar r` swaps the rebuilt exam.o into libexam.a.

`MANIFEST.txt` lists the sha256 of every file in src2d (with its origin, `same`/`MODIFIED`), every symlink target, every other main-tree header, and every prebuilt link input. Check it with
`grep -v '^#' MANIFEST.txt | sha256sum -c --quiet`.

## 3. Build

```
./build2d.sh                  # -> ../build2d/{libpressure_variational.so,native.exe}, RUNPATH=../build2d
IDENTICAL=1 ./build2d.sh      # -> ../build2d/identical/, original paths mapped (verification only; do not run)
EXTRA_LIB_CFLAGS=-DMY_SWITCH EXTRA_HOST_CFLAGS=... ./build2d.sh
```
A build takes about 15 s. The toolchain environment comes from `native_runtime_paths.json`: gcc 13.2 for the `.so`, and Intel MPI 2021.17 mpiicx/mpiifx (oneAPI 2025.3) for the host.

## 4. Verification (2026-11-25)

**Build comparison**
* `IDENTICAL=1` `.so`: byte-identical to the original (sha256 18ff1563…).
* `IDENTICAL=1` `native.exe`: every loadable section is byte-identical (.text, .rodata, .data, .dynsym, .dynstr, .dynamic, …).
  Only `.debug_info`, `.debug_str` and the build-id differ, because icx records its full command line (the `-o` path and the prefix-map flag) in DWARF. Evidence: `../build2d/identical/SECTION_COMPARE.txt`.
* The default build differs only in debug info and paths (RUNPATH, `__FILE__` strings).

**Run comparison** (`../runs/validate2d/COMPARISON.txt`): the same IC and environment, with 8 threads on cores 24–31.
* Checkpoints from the original and rebuilt binaries are bitwise identical, apart from two fields that are not physics state:
  * the `next` heap pointer in record bytes 0–7;
  * the header FNV checksum over those pointers (bytes 56–63).
* These two fields also differ between two runs of the original binary (`gresho_t0002_orig` vs `gresho_t0002_orig_repeat`). `compare_checkpoints.py` masks them.

| case | arms | result |
|---|---|---|
| Gresho, t = 0 → 0.002 (16 steps) | orig vs orig repeat; orig vs rebuilt | IDENTICAL |
| Gresho, t = 0 → 0.02 (160 steps, 5 dumps) | orig vs rebuilt | IDENTICAL |
| KH Re=1e5, t = 0 → 0.005 (40 steps, with .dye) | orig vs rebuilt; orig vs da975ce host | IDENTICAL |

The non-timing log lines are also identical, including `[VAR_PRESSURE_ACCEPT] … E= dE=`.

## 5. Running a 2D standard test

```
python3 run2d.py --env env/gresho.json  --ic $C/Research/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/gresho_refine128_t03/khout.000001.dat --out RUN --tstop 0.02 [--dump-dt .005]
python3 run2d.py --env env/kh.json      --ic $C/Research/OriginalPVVariationalKH_20261119_v1/initial/initial.dat --out RUN --tstop 0.5
python3 run2d.py --env env/sedov2d.json --ic $C/Research/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/common_sedov_glass_refinement_20261109_v1/n128_seed42/run128/khout.000001.dat --out RUN --tstop 0.1
```
* Defaults: `--exe`/`--lib` = `../build2d`, `--cores 24-31`, `nice 5`. Use `--set KEY=VAL` to add or override an env switch.
* `params.dat` is taken from the directory of the IC. The env files are copies of the archived run environments.
* For a modified build, compare against a reference run with `compare_checkpoints.py A B`.

Env switches read by this build:
* `GFS_HYDRO_MODE=dynamic_variational`: selects `gfs_variational_pressure_native()` (`gfs_material_ssprk2_native.inc:73`). Requires `GFS_MATERIAL_EVOLVE=1`. The other values are `dynamic_riemann` and unset (historical).
* `EUNHA_IC`: the variational gate (`gfs_variational_pressure_native.inc:49-55`) accepts `gresho`, `kh`, `sedov2d` and `rt`, and `cylinder` only with `GFS_MATERIAL_CYLINDER_NATIVE=1`.
  `rt` gives reflecting y walls (`c.bc[1]=1`); the others are periodic. The stage itself rejects `cylinder` (bc[0]=2, line 23).
  `noh2d` is not accepted. The Nov-25 2D Noh runs used the Riemann executable `noh_glass_approved_20261109_v1/native.exe`; the variational Noh attempt stopped at an operator preflight (failure 47).
* The gate also requires a single MPI rank, `GAS_EVOLMETHOD==3` in params.dat, a box origin at 0, and `GFS_MATERIAL_DT>0`.
* `GFS_MATERIAL_DT`: the dt cap (.000125 in all archived runs).
* `GFS_VAR_PRESSURE_CFL`: the cfl in all bounds below, in (0, 0.2], default 0.2.
* `GFS_VAR_PRESSURE_FROZEN=1` sets `c.dynamic=0`. **This does not run with this host:**
  * with `LAG_VAR_EXTENSIVE_ENERGY=1`, `gfs_var_set_extensive` returns 0 and the run aborts (operator.c:622). Tested: rc=99, `runs/validate2d/gresho_frozen_probe`.
  * without it, `gfs_vp_stage` returns 0 (line 23) on every attempt.
* `LAG_VAR_EXTENSIVE_ENERGY=1`: required, because the stage needs `extensive`.
* `GFS_VAR_PRESSURE_REUSE`: keeps the workspace between steps. Default on.
* `GFS_VAR_PRESSURE_RETRY_PREDICT=1`: predicted first trial and retry at the measured bound.
* `GFS_VAR_PRESSURE_EARLY_CFL`: rejects a trial early. Default on.
* `GFS_VAR_PRESSURE_GPU=0`.
* `LAG_VAR_GRAPH_PCG=0`, `LAG_CONTACT_SPARSE_RHS_TEST=1`, `LAG_FORWARD_SUPPORT_TEST=1`: as in the archived runs.
* KH only: `GFS_MATERIAL_REYNOLDS=100000`, `GFS_MATERIAL_DIFFUSION_BACKEND=c`.
* `GFS_VAR_FACE_AUDIT=1` prints `[VAR_FACE_WORK]`.
* Run control: `HYDRO_TSTOP`, `GFS_KDK_MAX_WINDOW` (= tstop − t0), `GFS_EXACT_STOP=1`, `EUNHA_DUMP_DT`.
* Other operator getenvs: `GFS_VAR_CYLINDER_BOX20`, `LAG_CHECK_CONTACT_BEFORE_REFINE`, `LAG_CLEARANCE_AUDIT`, `LAG_CONTACT_BATCH_PROBE`, `LAG_FACE_COUNTS`, `LAG_RT_RECORDED_CUTS`, `LAG_VAR_GRAPH_PROFILE`, `VP_RE_PAIR_DIAGNOSTIC`.

## 6. Where things are

Time-step selection, host `host/Exam/NativeU64/gfs_variational_pressure_native.inc`:
* line 117: `h = min(GFS_MATERIAL_DT, audit[0].dt, step ceiling)`.
* 121–130: optional predicted shrink.
* 157: the midpoint-state bound is re-evaluated (early CFL).
* 164: the step is rejected if `h > audit[1].dt`.
* 179–183: retry at the measured bound, or halve. At most 16 attempts.

Bounds, operator dynamic path `face_response_rhs` (`lib2d/src/face_response.inc`, called from operator.c:496). Here d is the generator separation, mu the normal velocity jump, and comp = max(0, −mu).
* **Face CFL**, line 148: `dt ≤ cfl·d / (c_i + c_j + 4·comp + |mu|)`.
* **AV (viscosity) bound**, lines 135–137 and 150:
  * `scale = ½(√V_i+√V_j)/d`
  * `deriv = ½(ρ_i+ρ_j)·A·max(½(c_i+c_j)+4comp, scale·(½(c_i+c_j)+4·scale·comp))`
  * `av_bound_i = Σ_faces deriv·(1/m_i + 1/√(m_i m_j))`
  * `dt ≤ 1/av_bound_i`
* **Cell acoustic/volume-rate bound**, line 193: `dt ≤ cfl·h/(c_i + h|Vdot_i|/V_i)` with `h = √V_i`.
* Physical viscosity, used when Re is set: `vp_physical_viscosity`, operator.c:394–444, `dt ≤ 1/max visc[i][10]`.
* Scalar/dye diffusion: vp_re_scalar.inc:114.
* The frozen (non-dynamic) path, unreachable with this host, uses the same forms: operator.c:556, 559 and 593, plus `vp_trial_bound` at 456–470.
* The AV pressure itself is `vp_cyl_pair_viscosity` in original_wall.inc:48–96. The `GFS_HELDOUT_EVOLVE` branch is at line 88, and the held-out delta is in heldout_viscosity.inc:113.

Stage energy update, host `gfs_vp_stage` (gfs_variational_pressure_native.inc:18–44). It is a midpoint SSP step:
* stage 1 at line 151: (b, b, r0, h/2);
* stage 2 at line 170: (b, a, r1, h);
* `power = −P_a·Vdot + (U_a/K_a)·Kdot + Σ_d (v_a − v_b − ½dv)·F` (lines 24 and 35);
* `U = U_b + h·power` (line 37) and `W = W_b + h·Wdot` (line 38). x and v are updated at lines 26–34.
* K is copied from b and is not advanced in the stage.

The rates come from face_response.inc:177–180: `Kdot = (heat − cov_work)·K/U`, `Vdot`, `udot = −P·Vdot + heat − cov_work`. The accepted state is written back at lines 255–266.

## 7. Not covered
* The RT late-time and performance variants (`rt2d-contact-cost/runs/rt-t125-*`, `rt-late-resident-contact-*`, Nov 25 06:00–07:00) loaded other libraries (feaafaf4, 51dc24dd, c0140789, 1df59ce0, and native 3effaa5a). They are not reproduced here.
* The same applies to the Mach-8 planar runs (b9c02bdd).
* `lib2d/` is the materialized tree. Steps 1–3 of the chain are documented from script reading; only the final result is checked, by the byte-identical `.so`.

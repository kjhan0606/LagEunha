# ADOPTED CONFIGURATION of the dynamic variational solver (user decision 2026-11-30: local ticks + metric split, in 1D, 2D and 3D).
# Since builds p29 / v134 / solver_cd60a these flags ARE the compiled defaults (gfs_var_adopted_defaults in src1d/src/suite.c,
# src2d/host/.../gfs_variational_pressure_native.inc, src_amg/gfs_variational3d_evolve.inc): a run without any switch gives the
# adopted algorithm; this file documents the set and keeps older launch scripts explicit. GFS_VAR_ARCHIVED_DEFAULTS=1 restores
# the archived meaning of unset switches. Builds: 1D src1d/build/$ADOPTED_1D, 2D build2d/$ADOPTED_2D, 3D build/$ADOPTED_3D.
ADOPTED_1D=p38; ADOPTED_2D=v232; ADOPTED_3D=solver_cd74a
# 2026-12-06 night (user: "기본빌드로"): 2D v232 = v227 + distributed runner (GFS_VAR_DIST=1, opt-in, periodic KH box): the block of the
# ranks is kept across steps and the start evaluation is taken over (v229), local-tick patches across ranks, design B (v230-v232).
# Single rank: identical to v221 in all 13 fields on the nine families and the Re 20 cylinder restart (runs/id232). The library
# differs from v227 only in the closure sums under the rank exchange (exterior share of the own cells; zero for whole-mesh blocks).
# 2026-12-06 evening (user: "승인. 진행해"): 2D v227 = v221 with the serial sections of the OpenMP code made parallel (v222 incidence
# lists without a unique reverse face, v223 cylinder mode / patch path, v224 work memory kept in the heap, v225-v226 zeroing and
# small loops, v227 test knob GFS_VAR_CQ_PAR_MIN). Same results: identical to v221 in all 13 fields on the first segment of the
# nine families and on the Re 20 cylinder restart (runs/id222, id225, id226, id227). 16 threads: cylinder 2.7x -> 8.8x, KH 5.4x -> 6.0x
# against one thread (runs/scaling221/scaling_v226.txt). GFS_VAR_INC_PAIRED=1, GFS_VAR_MALLOC_HEAP=0 restore the old paths.
# 2026-12-06 (user: "1: 승인"): 2D v221 = v220 (v218 + failure-safe ticks of the distributed runner, single rank unchanged) with the
# solid-body diffusion limits of v193-v197 OFF by default (GFS_VAR_CONDUCTION_IMPLICIT=1 restores them; GFS_VAR_VISCOSITY_NU runs only).
# Identity (runs/id221, Slurm 490987): v221 = v218 in all 13 fields on the first segment of the nine families; Re 20 cylinder
# v221 default = v218 with the limits switched off, v221 with the switch = v218 default. Basis: Astra reply 8 (the limits do not bound
# the row sums); runs without limits pass t=10.49 where the limited run collapsed (runs/cyl2x2 C, G, I).
# 2026-12-06 (user: "v218을 기본 2D로"): 2D v218 = v197 defaults + switches that are off by default (MPI distributed runner
# GFS_VAR_DIST, GFS_VAR_REGION_RE, GFS_VAR_CONTACT_ELASTIC, GFS_VAR_DIFF_LIMIT_ROWSUM, diagnostics) + bit-identical speed work of the local
# ticks (v213 parallel patch geometry + contact skip, v214/v215 lazy replay of held cells outside the patch slots + list loops, v216
# boundary buffers, v217 sparse weight table of patch grids, v218 parallel kinetic transpose with exterior samples). Identity with v197:
# all 13 fields of every cell identical on the first segment of all nine families (runs/id218: cyl, gresho, kepler, khi, noh, rp12, rp3,
# rt, sedov2d) and on Re 20 cylinder restarts (two settings) and KH 256 (runs/v213_ident). Same-core times v212 -> v218: cylinder with
# pair patches 85.9 -> 27.8 s, default cylinder 754.5 -> 591.4 s, KH 256 16.6 -> 15.9 s (figs/speed/tick_speed_v212_v218.png).
# 2026-12-05 (user: "v197로 올려"): 2D v197 = v187 + parallel efficiency v188-v192 (bit-identical to the serial code; v189 removes
# the run-to-run differences of the atomic bound sums) + solid-body diffusion limits v193-v197 (conductance of a face and viscous
# stress of a cell limited to what one step carries, level 1; GFS_VAR_VISCOSITY_NU runs only).
# 2026-12-05 (user: "v187 로 올려"): 2D v187 = v186 + heat conduction with the solid-body viscosity (GFS_VAR_VISCOSITY_NU runs only;
# chi = nu, GFS_VAR_PRANDTL overrides). Other tests are not touched by it.
# 2026-12-04 (user: "v186을 채택"): 2D v186 = v178 + switches that are off by default (pair-only ticks, viscosity with a solid body, continuous
# ticks with the solid, trace) + patch geometry fix at the solid + the bound of physics the patch has not (GFS_VAR_RE viscosity) limits the
# macro step + GFS_VAR_VISCOSITY_NU viscosity inside the patch operator. KH 128 Re 1e5 t=4->4.1: same step count, rms dv 3e-5 (runs/khre_cmp).
# No full regression was run with v186.
# 2026-12-04 (user: "v178 2D 채택 빌드로"): 2D v178 = v175 + the defaults table installed before the first operator call of the cylinder
# path (before it, cylinder runs had GFS_VAR_AV_SQUEEZE / GFS_VAR_HEAT_EXACT off) + switches that are off by default
# (GFS_VAR_BLOCK_SOLID, GFS_VAR_MESH_SPRING). Cylinder regression runs/fx_cyl: 1.80 / 2.39 % at t=3.5 (al_cyl 1.79 / 2.37).
# 2026-12-04 00:10: 3D solver_cd74a = cd73a with the row bound coupled_frequency in factored O(faces) form (same sums; snapshots
# bit-identical to cd73a in 3D Sedov and Noh); CPU per generator per macro step: Sedov 247 -> 218 us, Noh 109 us.
# 2026-12-03 23:55: 2D v175 = v174 + GFS_FV_CELL_SEARCH_LOCALW=1 (distance-resolved weight bound of the search block, the 3D rule
# LAG3D_TESS_LOCALW); regression runs/al_* equal to runs/ad_* (v174) in all nine families; 2D Sedov 110 -> 69 us per generator per macro step.
# 2026-12-03 (user: "1. 새 탐색을 기본값으로 2. 채택"): GFS_VAR_AV_SQUEEZE=2 (head-on repulsion, locally implicit) in the 1D, 2D and 3D
# defaults tables; vertex-ball candidate search of the cell construction in the defaults tables: GFS_FV_CELL_SEARCH_BALL=1 (2D),
# LAG3D_TESS_BALL=1 and LAG3D_TESS_LOCALW=1 (3D; distance-resolved weight bound of the search block). The search changes the
# cells only at round-off. Previous builds: 1D p37, 2D v169, 3D solver_cd71a (set the switches to 0 to reproduce them).
# 2026-12-03: v169 = v161 and cd71a = cd68a in physics (bitwise in tests); OpenMP gathers that keep the serial summation order.
# 2026-12-02 (user: "채택"): GFS_VAR_HEAT_EXACT=1 in the 2D and 3D defaults tables: the slip heat is defined as the slip work l.y
# (non-negative sweep terms scaled to it; defects above 1e-6 still fail). 1D computes its slip heat per edge and has no such identity.
# Previous builds: 2D v159, 3D solver_cd66a.
# 2026-12-01 (user: "기본값으로 채택"): GFS_VAR_KIN_GEOM=1, geometric metric of the kinematic fit (no impedances; the slip keeps
# them), in the 1D, 2D and 3D defaults tables. Previous builds: 1D p33, 2D v143, 3D solver_cd63a.
# the three switches adopted on 2026-11-30 (same names and values in the three codes)
ADOPTED_NEW="GFS_VAR_METRIC_SPLIT=2 GFS_VAR_BLOCK_KDK=6 GFS_VAR_BLOCK_REGION=3 GFS_VAR_BLOCK_REJECT=1"
# 1D (suite runner: KEY=VAL ...)
ADOPTED_1D_FLAGS="GFS_VAR_AV_SYMMETRIC=1 GFS_VAR_AV_BOUND_IMPEDANCE=1 GFS_VAR_FACE_BOUND_HESSIAN=1 GFS_VAR_AV_PAIR_SIGNAL=1 GFS_VAR_AV_IMPEDANCE_SPLIT=1 GFS_VAR_OWNERSHIP_SCALE=1e9 GFS_VAR_AV_FIT=1 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 GFS_VAR_WEIGHT_LOCAL=8 GFS_VAR_AV_NATIVE_FLOOR=0 GFS_VAR_BOUND_COUPLED=1 GFS_VAR_NO_CFL_RETRY=1 GFS_VAR_PAIR_BLOCK=1 GFS_VAR_WALL_APPROACH=0 GFS_VAR_KIN_GEOM=1 $ADOPTED_NEW"
# 2D (run2d.py: --set KEY=VAL ...)
ADOPTED_2D_KV="GFS_VAR_AV_SYMMETRIC=1 GFS_VAR_FACE_BOUND_HESSIAN=1 GFS_VAR_AV_BOUND_IMPEDANCE=1 GFS_VAR_CONTACT_DISCRETE=1 GFS_VAR_AV_PAIR_SIGNAL=1 GFS_VAR_AV_IMPEDANCE_SPLIT=1 GFS_VAR_AV_FIT=1 GFS_VAR_AV_NATIVE_FLOOR=0 GFS_VAR_AV_STRAIN_SWITCH=0 GFS_VAR_VOLUME_MATCH=2 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 GFS_VAR_OWNERSHIP_SCALE=1e9 GFS_VAR_WEIGHT_LOCAL=8 GFS_VAR_NO_CFL_RETRY=1 GFS_VAR_BOUND_COUPLED=1 GFS_VAR_PAIR_BLOCK=1 GFS_VAR_WALL_APPROACH=0 GFS_VAR_KIN_GEOM=1 GFS_VAR_HEAT_EXACT=1 $ADOPTED_NEW"
ADOPTED_2D_SET=$(for kv in $ADOPTED_2D_KV; do printf -- '--set %s ' $kv; done)
# 3D (local3d_run.sh / LAGFORCE_run3d.sbatch: KEY=VAL ...)
ADOPTED_3D_FLAGS="GFS_VAR_AV_FIT=1 GFS_VAR_AV_IMPEDANCE_SPLIT=1 GFS_VAR_AV_NATIVE_FLOOR=0 GFS_VAR_AV_PAIR_SIGNAL=1 GFS_VAR_AV_STRAIN_SWITCH=0 GFS_VAR_BOUND_COUPLED=1 GFS_VAR_OWNERSHIP_SCALE=1e9 GFS_VAR_PAIR_BLOCK=1 GFS_VAR_VOLUME_MATCH=2 GFS_VAR_WALL_APPROACH=0 GFS_VAR_WEIGHT_LOCAL=8 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 LAG3D_SUPPORT_SAME_DT=1 GFS_VAR_KIN_GEOM=1 GFS_VAR_HEAT_EXACT=1 $ADOPTED_NEW"

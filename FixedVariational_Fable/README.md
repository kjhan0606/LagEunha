# FixedVariational_Fable (dynamic variational solver, 1D/2D/3D)

Snapshot of the working tree `/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1` (sources, build commands,
run/analysis scripts and notes; no binaries, run outputs or backup copies). It builds against the main tree
`Git_publish_native20pi_contact_20261104_v1` (branch `codex/native20pi-contact-audit-20261104`).

- `src1d/`  1D code (`python3 src1d/build1d.py src1d/build/pNN`)
- `src2d/`  2D library + host (`OUT=$PWD/build2d/vNNN bash src2d/build2d.sh`), `src2d/run2d.py` launcher,
  `src2d/tools/unified_initial2d.c` (initial conditions; GFS_KH_DRHO)
- `src_amg/` 3D solver sources; build command `src_amg/build3d_command_cd55.json` (replace the output name)
- `runs/*.sh` run/chain/watch scripts, `runs/ADOPTED_FLAGS.sh` adopted configuration and builds,
  `runs/JOBS.txt` complete log of runs, decisions and results
- `analysis/` analysis and figure scripts; `session_tools/` helper files from the working sessions
- Adopted builds at this snapshot: 1D p37, 2D v168 (v161 physics + OpenMP), 3D solver_cd71a (cd68a physics + OpenMP)

import hashlib, os, subprocess, sys
from pathlib import Path
SP=Path(sys.argv[1])
C='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1'
R=C+'/Research'
CN=R+'/VariationalGeometricSupport_20261122_v1/orbit/forest_kinetic_bins/certified_native'
I=CN+'/pressure_work_3d/rt2d-contact-cost/runs/sedov_full_heldout_viscosity_outer_evolve/instrumented'
FD=R+'/VariationalSharedFaceEvolution_20261120_v1/conservative_surface/standard_pairs/impedance_trace/local_fraction/common_rate/integrated_fluid_work/shock_weight_impedance/face_motion/pressure_history/planar/face_difference'
V=R+'/VariationalCylinderFaceResponse_20261120_v1/source'
G=CN+'/gresho'
D='/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1'
S=Path(D+'/src2d')
def h(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def origin(rel):
    if rel.startswith('lib2d/ext/certified_native/'):return CN+'/'+rel.split('/')[-1]
    if rel.startswith('lib2d/ext/face_difference/'):return FD+'/'+rel.split('/')[-1]
    if rel.startswith('lib2d/ext/vcfr_source/'):return V+'/'+rel.split('/')[-1]
    if rel.startswith('lib2d/'):return I+'/'+rel[len('lib2d/'):]
    if rel.startswith('host/ext/material_work/'):return FD+'/material_work/'+rel.split('/')[-1]
    if rel.startswith('host/Exam/'):return G+'/'+rel
    return None
L=[]
L.append('# MANIFEST for src2d/ (2D dynamic-variational native.exe + libpressure_variational.so)')
L.append('# Generated 2026-11-25. All hash lines are "sha256  absolute-path":')
L.append('#   grep -v "^#" MANIFEST.txt | sha256sum -c --quiet')
L.append('#')
L.append('# A. Files in src2d/. Provenance column in the comment: origin file, and')
L.append('#    "same" = byte-identical to origin, "MODIFIED" = only an #include path repointed into src2d.')
rows=[]
for p in sorted(S.rglob('*')):
    if p.is_symlink() or not p.is_file() or p.name=='MANIFEST.txt':continue
    rel=str(p.relative_to(S));o=origin(rel)
    tag='new (this copy)' if o is None else (('same' if Path(o).read_bytes()==p.read_bytes() else 'MODIFIED')+' <- '+o)
    rows.append((h(p),str(p),tag))
for a,b,t in rows:L.append(f'#   {Path(b).relative_to(S)}: {t}')
for a,b,t in rows:L.append(f'{a}  {b}')
L.append('#')
L.append('# B. host/Exam symlinks (kept as in certified_native/gresho/host/Exam; all point into the')
L.append('#    unmodified main tree). Hash is of the link target.')
links=sorted(p for p in (S/'host').rglob('*') if p.is_symlink())
for p in links:L.append(f'{h(p.resolve())}  {os.readlink(p)}')
L.append('#')
L.append('# C. Other unmodified main-tree headers resolved via -I or absolute #include (gcc/icx -M), not symlinked above.')
targets={os.readlink(p) for p in links}
deps=set()
for f in ('lib_deps.txt','host_deps.txt'):
    for line in open(SP/f):
        x=line.strip()
        if x and not x.startswith(str(S)):deps.add(os.path.normpath(x))
for x in sorted(deps-targets):L.append(f'{h(x)}  {x}')
L.append('#')
L.append('# D. Prebuilt link inputs (linker -t trace), not rebuilt by build2d.sh.')
L.append('#    bounded/build/{libexam.a,libcyl.a,libkh.a,diffusion_runtime.o} are copied into build2d/ first;')
L.append('#    libexam.a then gets the rebuilt exam.o via "ar r" (same as gresho/build.py).')
B=R+'/VariationalGeometricSupport_20261122_v1/orbit/bounded/build'
pre=[B+'/'+n for n in ('libexam.a','libcyl.a','libkh.a','diffusion_runtime.o')]
for line in open(SP/'link_inputs.txt'):
    x=line.strip()
    if x.startswith(C) or x.startswith('/home/kjhan/local'):pre.append(x)
for x in sorted(set(pre)):L.append(f'{h(x)}  {x}')
L.append('#')
L.append('# E. Original artifacts reproduced, and the run inputs used for validation.')
for x in [I+'/build/libpressure_variational.so', G+'/build/native.exe', G+'/build/exam.o',
          R+'/VariationalGeometricSupport_20261122_v1/orbit/bounded/build/native.exe',
          R+'/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/gresho_refine128_t03/khout.000001.dat',
          R+'/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/gresho_refine128_t03/params.dat',
          R+'/OriginalPVVariationalKH_20261119_v1/initial/initial.dat',
          R+'/OriginalPVVariationalKH_20261119_v1/initial/params.dat',
          R+'/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/common_sedov_glass_refinement_20261109_v1/n128_seed42/run128/khout.000001.dat',
          R+'/MaterialVolume_20261105/material_finite_slack_20261107_v1/native_runtime_paths.json']:
    L.append(f'{h(x)}  {x}')
L.append('#')
L.append('# F. Toolchain (not hashed): gcc 13.2.0 (/opt/ohpc/pub/compiler/gcc/13.2.0), Intel oneAPI 2025.3.0 icx/ifx via')
L.append('#    Intel MPI 2021.17 mpiicx/mpiifx, MKL = /opt/ohpc/pub/intel/oneapi/mkl/latest, CUDA 13.0.2 runtime.')
(S/'MANIFEST.txt').write_text('\n'.join(L)+'\n')
print(len(L))

import sys, glob, os, re, time
sys.path.insert(0,'analysis'); import kepler_score as ks
import numpy as np
do = len(sys.argv)>1 and sys.argv[1]=='DELETE'
now=time.time(); dele=[]; rep=[]
def seg(d, half):
    if os.environ.get('THIN_ONLY') and not d.startswith(os.environ['THIN_ONLY']): return
    fs=sorted(glob.glob(d+'/cylmat.*.dat'))
    if len(fs)<3: return
    if now-max(os.path.getmtime(f) for f in fs)<3600: rep.append((d,'SKIP active',0)); return
    keep={fs[0],fs[-1]}
    if half:
        st=np.array([ks.stamp(f) for f in fs])
        for t in np.arange(0,st.max()+.26,.5):
            k=int(np.argmin(abs(st-t)))
            if abs(st[k]-t)<.02: keep.add(fs[k])
    b=0
    for f in fs:
        if f in keep: continue
        for x in (f,f+'.exterior',f+'.stream'):
            if os.path.isfile(x) and not os.path.islink(x): dele.append(x); b+=os.path.getsize(x)
    rep.append((d,'keep %d of %d'%(len(keep),len(fs)),b))
for d in sorted(glob.glob('runs/subcyl800_m03*/to_t*')): seg(d,True)
for d in sorted(glob.glob('runs/subcyl_pairtest/*/')): seg(d.rstrip('/'),False)
pat=re.compile(r'^(cyl2d_v\d+_.*|sq_cyl|ad_cyl|bl_cyl)_t[0-9.]+$')
for d in sorted(glob.glob('runs/*')):
    if os.path.isdir(d) and pat.match(os.path.basename(d)): seg(d,False)
tot=sum(r[2] for r in rep)
fam={}
for d,m,b in rep:
    k=re.sub(r'(_t[0-9.]+|/to_t.*)$','',d); fam[k]=fam.get(k,0)+b
for k in sorted(fam,key=fam.get,reverse=True)[:40]: print('%8.1f GB  %s'%(fam[k]/1e9,k))
print([r for r in rep if 'SKIP' in r[1]])
print('files',len(dele),'total %.1f GB'%(tot/1e9))
if do:
    with open('runs/DELETED_2026-12-04.txt','a') as L:
        for x in dele: os.remove(x); L.write(x+'\n')
    print('deleted')

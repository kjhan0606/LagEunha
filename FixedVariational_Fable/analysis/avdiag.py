import sys,numpy as np
rows={'c':[],'o':[]}
for l in open(sys.argv[1],errors='ignore'):
    if l.startswith('[AVDIAG]'):
        p=l.split();rows[p[1]].append([float(x.split('=')[1]) for x in p[2:]])
bins=[0,.35,.5,.8,1.0,3]
tot=0;parts=[]
for k,name in (('c','closing'),('o','opening')):
    a=np.array(rows[k]);d,h,A,u,rec,frac,dl,z,r=a.T;x=d/h;heat=A*dl*u
    for zn,(r0,r1) in (('core r<.15',(0,.15)),('peak .15-.25',(.15,.25)),('shear .25-.4',(.25,.4)),('outside r>.4',(.4,9))):
        s=(r>=r0)&(r<r1);floor=frac*u>np.maximum(rec,0)
        parts.append((name,zn,heat[s].sum(),heat[s&floor].sum(),heat[s&(x<.5)].sum(),(dl[s]/u[s]).mean(),frac[s].mean(),np.average(frac[s],weights=heat[s]+1e-300),np.average(np.minimum(np.maximum(rec[s],0)/u[s],1),weights=heat[s]+1e-300)))
        tot+=heat[s].sum()
print('%-8s %-14s %8s %10s %10s %9s %7s %10s %12s'%('sign','zone','heat%','by floor%','d<.5h %','<dl/u>','<frac>','frac|heat','rec/u|heat'))
for p in parts:print('%-8s %-14s %8.1f %10.1f %10.1f %9.3f %7.3f %10.3f %12.3f'%(p[0],p[1],100*p[2]/tot,100*p[3]/tot,100*p[4]/tot,p[5],p[6],p[7],p[8]))

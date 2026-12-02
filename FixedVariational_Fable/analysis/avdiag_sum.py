import sys,numpy as np
for path in sys.argv[1:]:
    c=[];o=[]
    for l in open(path,errors='ignore'):
        if l.startswith('[AVDIAG]'):
            p=l.split();(c if p[1]=='c' else o).append([float(x.split('=')[1]) for x in p[2:]])
    out=[]
    for nm,a in (('closing',np.array(c)),('opening',np.array(o))):
        d,h,A,u,rec,frac,dl,z,r=a.T;s=(r>.15)&(r<.4);heat=(A*dl*u)[s]
        out.append('%s: faces %d sum A*delta*u %.4g  heat-weighted delta/u %.3f  mean max(rec,0)/u %.3f'%(nm,s.sum(),heat.sum(),np.average((dl/u)[s],weights=heat+1e-300),np.mean(np.minimum(np.maximum(rec[s],0)/u[s],1))))
    print(path.split('/')[-2],' | '.join(out))

import numpy as np, itertools
from scipy.spatial import Voronoi, ConvexHull
rng=np.random.default_rng(1)
def cell(points,i0):
    D=points.shape[1]; v=Voronoi(points); out=[]
    for (a,b),rv in zip(v.ridge_points,v.ridge_vertices):
        if i0 not in (a,b) or -1 in rv: continue
        j=b if a==i0 else a; r=points[j]-points[i0]; d=np.linalg.norm(r); n=r/d
        P=v.vertices[rv]
        if D==2: A=np.linalg.norm(P[0]-P[1])
        else:
            # project to plane
            e1=np.cross(n,[1,0.3,0.2]); e1/=np.linalg.norm(e1); e2=np.cross(n,e1)
            q=np.c_[P@e1,P@e2]; A=ConvexHull(q).volume
        out.append((j,r,d,n,A))
    reg=v.regions[v.point_region[i0]]; V=ConvexHull(v.vertices[reg]).volume
    return out,V
def lattice(kind,M,n=3):
    D=M.shape[0]; rg=range(-n,n+1); pts=[]
    for idx in itertools.product(rg,repeat=D):
        b=np.array(idx,float)
        if kind=='sq' or kind=='sc': pts.append(b)
        elif kind=='hex': pts.append(b[0]*np.array([1,0])+b[1]*np.array([.5,np.sqrt(3)/2]))
        elif kind=='bcc': pts+= [b,b+.5]
        elif kind=='fcc': pts+= [b,b+[.5,.5,0],b+[.5,0,.5],b+[0,.5,.5]]
    p=np.array(pts)@M.T; i0=np.argmin((p**2).sum(1)); return p,i0
def rot(D):
    Q,_=np.linalg.qr(rng.normal(size=(D,D))); return Q
def analyse(kind,D,squash=1.0,nrot=40):
    res=[];fac=[]
    for _ in range(nrot):
        Q=rot(D); S=np.eye(D); S[1:,1:]*=squash   # radial = x axis, tangential compressed
        p,i0=lattice(kind,S@Q); p=p+1e-9*rng.normal(size=p.shape)
        fs,V=cell(p,i0); x=np.array([1.]+[0]*(D-1))
        for (j,r,d,n,A) in fs:
            sh=sum(A2*abs(n2@n) for (_,_,_,n2,A2) in fs)/2; fac.append((abs(n@x),d*sh/V,A*d))
        # planar shock, normal x, plane just downstream (x<0 side shocked: inflow toward -x ... take neighbours with r.x<-eps shocked, dv=+1*x relative)
        for (j,r,d,n,A) in fs:
            if -(n@x)<0.5: continue           # pair roughly along shock normal, j downstream
            M=np.zeros((D,D)); b=np.zeros(D)
            for (k,rk,dk,nk,Ak) in fs:
                if k==j: continue
                w=Ak*dk; dv=1.0 if rk@x<-1e-6 else 0.0   # x-velocity jump of shocked neighbours
                M+=w*np.outer(rk,rk)/dk**2; b+=w*rk/dk**2*dv*0+0
                b+=w*rk*dv/dk**2
            g=np.linalg.solve(M,b)             # gradient of v_x
            pred=(g@r)*(n@x); closing=-(1.0)*(n@x)*(-1)  # dv_x=1 at j: n.(vi-vj) = -n_x
            closing=-(n@x); res.append(1-(-pred)/closing if closing>0 else np.nan)
    fac=np.array(fac); res=np.array(res)
    al=fac[:,0]; f=fac[:,1]; w=fac[:,2]
    print(f"{kind} D={D} squash={squash}: LOO deficit/closing mean {np.nanmean(res):.2f} (min {np.nanmin(res):.2f}); d/chord all {np.average(f,weights=w):.2f}, radial(|n.x|>.8) {np.average(f[al>.8],weights=w[al>.8]) if (al>.8).any() else np.nan:.2f}, tangential(|n.x|<.3) {np.average(f[al<.3],weights=w[al<.3]) if (al<.3).any() else np.nan:.2f}")
for kind,D in (('sq',2),('hex',2),('sc',3),('bcc',3),('fcc',3)):
    for sq in (1.0,0.25): analyse(kind,D,sq)
# damped Jacobi realised fraction after 8 sweeps
for name,D,nb in (('hex',2,[(1,0),(.5,3**.5/2),(-.5,3**.5/2)]),('bcc',3,[(1,1,1),(1,1,-1),(1,-1,1),(-1,1,1)])):
    nb=np.array(nb,float); nb/=np.linalg.norm(nb[0]); 
    for kh in (np.pi/2,np.pi/4,np.pi/8):
        k=np.zeros(D);k[0]=kh; mu=1-np.mean(np.cos(nb@k)); print(name,f"kh={kh:.2f} mu={mu:.3f} unrealised after 8 sweeps {(1-mu/2)**8:.2f}")

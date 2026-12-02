#!/usr/bin/env python3
"""Gresho velocity L1 split: azimuthal-mean v_phi profile error vs residual (noise) around the mean. Read-only."""
import os,sys
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gresho2d_compare.py')).read().split('def E(z)')[0])
import numpy as np
edges=np.linspace(0,.5,41)
for k,cp in runs.items():
    z=read_state(cp);d=z[:,:2]-.5;r=np.linalg.norm(d,axis=1);u=d/np.maximum(r,1e-30)[:,None]
    m=z[:,6];vel=z[:,2:4];eph=np.c_[-u[:,1],u[:,0]]
    vphi=np.sum(vel*eph,1);vr=np.sum(vel*u,1)
    ut=np.where(r<.2,5*r,np.where(r<.4,2-5*r,0));den=np.sum(m*ut)
    b=np.digitize(r,edges)-1;mean=np.zeros(len(edges));
    for i in range(len(edges)):
        s=b==i
        if s.any():mean[i]=np.average(vphi[s],weights=m[s])
    mv=mean[np.clip(b,0,len(edges)-1)]
    prof=np.sum(m*abs(mv-ut))/den; noise=np.sum(m*np.sqrt((vphi-mv)**2+vr**2))/den
    tot=np.sum(m*np.linalg.norm(vel-ut[:,None]*eph,axis=1))/den
    pk=[np.max(mean[(edges[:-0 or None]>=.15)&(edges<=.25)])]
    print('%-10s total=%.4f profile=%.4f noise(vphi-dev,vr)=%.4f peak_mean_vphi=%.4f(1.0) Ek/Ek0=%.5f'%(k,tot,prof,noise,pk[0],np.sum(m*np.sum(vel**2,1))/np.sum(m*ut**2)))

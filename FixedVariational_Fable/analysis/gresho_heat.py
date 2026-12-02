import sys,re,numpy as np
for L in sys.argv[1:]:
    rows=[];fw=[]
    for l in open(L,errors='ignore'):
        if l.startswith('[VAR_FACE_WORK]'):fw.append(dict(re.findall(r'(\w+)=(\S+)',l)))
        elif l.startswith('[VAR_PRESSURE_ACCEPT]'):
            d=dict(re.findall(r'(\w+)=(\S+)',l))
            if fw:rows.append((float(d['t']),float(d['dt']),float(fw[-1]['heat']),float(fw[-1]['weight_heat']),int(d['active'])))
            fw=[]
    a=np.array(rows);print(L)
    for t0 in np.arange(0,.6,.05):
        s=(a[:,0]>t0)&(a[:,0]<=t0+.05)
        if s.any():print(' t=%.2f-%.2f heat=%.4g weight_heat=%.4g active=%.0f'%(t0,t0+.05,np.average(a[s,2],weights=a[s,1]),np.average(a[s,3],weights=a[s,1]),a[s,4].mean()))

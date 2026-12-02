import sys,os
sys.argv=[sys.argv[0]]+sys.argv[1:]
exec(open('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis/gresho2d_compare.py').read().split('ref=branch.D')[0].replace('__file__',"'"+os.path.abspath(sys.argv[0])+"'"))
R='/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/'
a=read_state(R+'defchk_noh2d_v161/khout.000209.dat');b=read_state(R+'kg_noh_t0.6/khout.000209.dat')
d=abs(a-b);print('identical columns',[(d[:,c].max()==0) for c in range(13)]);print('max abs diff',d.max(axis=0))

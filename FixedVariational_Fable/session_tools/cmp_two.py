import sys,os
files=os.environ['CMP_FILES'].split()
sys.argv=[sys.argv[0]]
exec(open('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis/gresho2d_compare.py').read().split('ref=branch.D')[0].replace('__file__',"'"+os.path.abspath(__file__)+"'"))
z=[read_state(f) for f in files]
names=['x','y','vx','vy','c4','c5','m','U','V','W','c10','c11','id']
for k in range(1,len(z)):
    d=abs(z[k]-z[0]);sc=abs(z[0]).max(axis=0)
    print(os.path.basename(os.path.dirname(files[k])),' '.join('%s %.1e'%(names[c],d[:,c].max()) for c in (0,2,6,7,8,9)))

import os,sys
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'sedov2d_compare.py')).read()
src=src.replace("os.execve(sys.executable,[sys.executable,'-B',__file__,","os.execve(sys.executable,[sys.executable,'-B',os.path.abspath(sys.argv[0]),")
src=src[:src.index("json.dump(out")]
import io,contextlib
buf=io.StringIO()
with contextlib.redirect_stdout(buf):exec(compile(src,'sedov2d_compare.py','exec'))
c=rr[:-1]+.5*np.diff(rr);names=[k for k in maps if k!='dynamic_orig']
print('ring-mean PRESSURE; r/R  theory '+' '.join('%9s'%k[:9] for k in names))
for i in range(len(c)):
    if .0<c[i]/R<1.1 and i%2==0:print('%.3f  %7.4f '%(c[i]/R,th[1][i])+' '.join('%9.4f'%rings(maps[k][1])[i] for k in names))
w=wts/wts.sum()
for a,b in [(0,.5),(.5,.8),(.8,.95),(.95,1.0),(1.0,1.06),(1.06,1.3)]:
    s=(c/R>=a)&(c/R<b)
    print('zone r/R[%.2f,%.2f) P L1 contribution: '%(a,b)+' '.join('%s %.4f'%(k[:9],np.sum(w[s]*abs(rings(maps[k][1])[s]-th[1][s]))/np.sum(w*th[1])) for k in names))

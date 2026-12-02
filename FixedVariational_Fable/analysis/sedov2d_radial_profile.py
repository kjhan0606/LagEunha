import os,sys
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'sedov2d_compare.py')).read()
src=src.replace("os.execve(sys.executable,[sys.executable,'-B',__file__,","os.execve(sys.executable,[sys.executable,'-B',os.path.abspath(sys.argv[0]),")
src=src[:src.index("json.dump(out")]
import io,contextlib
buf=io.StringIO()
with contextlib.redirect_stdout(buf):exec(compile(src,'sedov2d_compare.py','exec'))
c=rr[:-1]+.5*np.diff(rr);names=[k for k in maps if k!='dynamic_orig']
print('r/R     theory '+' '.join('%9s'%k[:9] for k in names)+'   (ring-mean density; then |err| contribution by zone)')
for i in range(len(c)):
    if .55<c[i]/R<1.2:print('%.3f  %7.3f '%(c[i]/R,th[0][i])+' '.join('%9.3f'%rings(maps[k][0])[i] for k in names))
w=wts/wts.sum()
for lo,hi in ((0,.8),(.8,.95),(.95,1.0),(1.0,1.06),(1.06,1.3)):
    s=(c/R>=lo)&(c/R<hi);print('zone r/R[%.2f,%.2f) L1 contribution: '%(lo,hi)+' '.join('%s %.4f'%(k[:9],np.sum(w[s]*np.abs(rings(maps[k][0])[s]-th[0][s]))/np.sum(w*th[0])) for k in names))

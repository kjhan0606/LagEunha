import numpy as np
def clip(P, a, b):      # keep a.x <= b
    out = []
    for k in range(len(P)):
        p, q = P[k], P[(k+1) % len(P)]; fp, fq = a@p-b, a@q-b
        if fp <= 0: out.append(p)
        if (fp < 0) != (fq < 0) and fp != fq: out.append(p+(q-p)*fp/(fp-fq))
    return out
def area(P):
    P = np.asarray(P); x, y = P[:, 0], P[:, 1]; return .5*(x*np.roll(y, -1)-np.roll(x, -1)*y).sum()

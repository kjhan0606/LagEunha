"""Exact 1D Riemann solver for the ideal-gas Euler equations (Toro, ch. 4)."""
import numpy as np


def _f(p, rk, pk, g):
    ck = np.sqrt(g * pk / rk)
    if p > pk:
        A = 2.0 / ((g + 1.0) * rk)
        B = (g - 1.0) / (g + 1.0) * pk
        s = np.sqrt(A / (p + B))
        return (p - pk) * s, s * (1.0 - 0.5 * (p - pk) / (p + B))
    pr = p / pk
    return (2.0 * ck / (g - 1.0) * (pr ** ((g - 1.0) / (2.0 * g)) - 1.0),
            pr ** (-(g + 1.0) / (2.0 * g)) / (rk * ck))


def star(rl, ul, pl, rr, ur, pr, g):
    """Return p*, u*, rho*_L, rho*_R."""
    p = max(0.5 * (pl + pr), 1e-12)
    for _ in range(200):
        fl, dfl = _f(p, rl, pl, g)
        fr, dfr = _f(p, rr, pr, g)
        pn = max(p - (fl + fr + ur - ul) / (dfl + dfr), 1e-14)
        done = abs(pn - p) <= 1e-15 * (pn + p)
        p = pn
        if done:
            break
    fl, _ = _f(p, rl, pl, g)
    fr, _ = _f(p, rr, pr, g)
    u = 0.5 * (ul + ur) + 0.5 * (fr - fl)
    gr = (g - 1.0) / (g + 1.0)

    def rstar(rk, pk):
        if p > pk:
            return rk * (p / pk + gr) / (gr * p / pk + 1.0)
        return rk * (p / pk) ** (1.0 / g)

    return p, u, rstar(rl, pl), rstar(rr, pr)


def sample(xi, rl, ul, pl, rr, ur, pr, g):
    """Solution (rho, u, p) at the similarity coordinates xi = (x - x0)/t."""
    xi = np.asarray(xi, dtype=float)
    ps, us, rsl, rsr = star(rl, ul, pl, rr, ur, pr, g)
    cl = np.sqrt(g * pl / rl)
    cr = np.sqrt(g * pr / rr)
    rho = np.empty_like(xi)
    u = np.empty_like(xi)
    p = np.empty_like(xi)
    L = xi <= us
    R = ~L
    # left of the contact
    if ps > pl:
        s = ul - cl * np.sqrt((g + 1.0) / (2.0 * g) * ps / pl + (g - 1.0) / (2.0 * g))
        pre = L & (xi < s)
        post = L & ~pre
        rho[pre], u[pre], p[pre] = rl, ul, pl
        rho[post], u[post], p[post] = rsl, us, ps
    else:
        csl = cl * (ps / pl) ** ((g - 1.0) / (2.0 * g))
        head, tail = ul - cl, us - csl
        pre = L & (xi < head)
        fan = L & (xi >= head) & (xi < tail)
        post = L & (xi >= tail)
        rho[pre], u[pre], p[pre] = rl, ul, pl
        rho[post], u[post], p[post] = rsl, us, ps
        cf = 2.0 / (g + 1.0) * (cl + 0.5 * (g - 1.0) * (ul - xi[fan]))
        u[fan] = 2.0 / (g + 1.0) * (cl + 0.5 * (g - 1.0) * ul + xi[fan])
        rho[fan] = rl * (cf / cl) ** (2.0 / (g - 1.0))
        p[fan] = pl * (cf / cl) ** (2.0 * g / (g - 1.0))
    # right of the contact
    if ps > pr:
        s = ur + cr * np.sqrt((g + 1.0) / (2.0 * g) * ps / pr + (g - 1.0) / (2.0 * g))
        pre = R & (xi > s)
        post = R & ~pre
        rho[pre], u[pre], p[pre] = rr, ur, pr
        rho[post], u[post], p[post] = rsr, us, ps
    else:
        csr = cr * (ps / pr) ** ((g - 1.0) / (2.0 * g))
        head, tail = ur + cr, us + csr
        pre = R & (xi > head)
        fan = R & (xi <= head) & (xi > tail)
        post = R & (xi <= tail)
        rho[pre], u[pre], p[pre] = rr, ur, pr
        rho[post], u[post], p[post] = rsr, us, ps
        cf = 2.0 / (g + 1.0) * (cr - 0.5 * (g - 1.0) * (ur - xi[fan]))
        u[fan] = 2.0 / (g + 1.0) * (-cr + 0.5 * (g - 1.0) * ur + xi[fan])
        rho[fan] = rr * (cf / cr) ** (2.0 / (g - 1.0))
        p[fan] = pr * (cf / cr) ** (2.0 * g / (g - 1.0))
    return rho, u, p

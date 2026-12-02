#!/usr/bin/env python3
"""Check each quadrant pair of the 2D Riemann initial data against the 1D wave
conditions that define the Lax & Liu configuration.

For every interface the two states are reduced to a 1D problem along the
interface normal (a = low-coordinate side, b = high-coordinate side) and two
independent checks are printed:
  1. direct jump conditions: contact ([p] = 0, [un] = 0), shock (Rankine-Hugoniot
     [un]^2 = [p][rho]/(rho_a rho_b), Hugoniot density ratio, [ut] = 0,
     compressive un_a > un_b) or rarefaction (equal entropy, Riemann invariant);
  2. the exact 1D Riemann solution: relative strength of the left acoustic wave
     (p*/p_a - 1), the contact (rho*_b/rho*_a - 1) and the right acoustic wave
     (p*/p_b - 1).  A single-wave interface has exactly one non-negligible entry
     (a contact may in addition carry a pure slip in ut).
"""
import numpy as np

from euler2d_ref import CONFIGS
from exact_riemann import star

G = 1.4
EXPECT = {3: dict(i21='shock', i32='shock', i34='shock', i41='shock'),
          4: dict(i21='shock', i32='shock', i34='shock', i41='shock'),
          6: dict(i21='contact', i32='contact', i34='contact', i41='contact'),
          12: dict(i21='shock', i32='contact', i34='contact', i41='shock')}
TOL = 2e-3


def reduce(q, normal):
    rho, u, v, p = q
    return (rho, u, v, p) if normal == 'x' else (rho, v, u, p)


def analyse(a, b):
    ra, ua, ta, pa = a
    rb, ub, tb, pb = b
    out = {}
    out['dp'] = (pb - pa) / max(pa, pb)
    out['dun'] = ub - ua
    out['dut'] = tb - ta
    out['rh_mom'] = (ua - ub) ** 2 - (pa - pb) * (ra - rb) / (ra * rb)
    hi, lo = (a, b) if pa > pb else (b, a)
    pr = hi[3] / lo[3]
    hug = ((G + 1) * pr + (G - 1)) / ((G - 1) * pr + (G + 1))
    out['rh_hug'] = (hi[0] / lo[0]) / hug - 1.0
    out['speed'] = (ra * ua - rb * ub) / (ra - rb) if ra != rb else float('nan')
    out['dS'] = (pb / rb ** G) / (pa / ra ** G) - 1.0
    ca, cb = np.sqrt(G * pa / ra), np.sqrt(G * pb / rb)
    out['rinv'] = abs(ub - ua) - 2.0 / (G - 1) * abs(ca - cb)
    ps, us, rsa, rsb = star(ra, ua, pa, rb, ub, pb, G)
    out['wL'] = ps / pa - 1.0
    out['wC'] = rsb / rsa - 1.0
    out['wR'] = ps / pb - 1.0
    if abs(out['dp']) < TOL and abs(out['dun']) < TOL:
        kind = 'contact'
    elif (abs(out['rh_mom']) < TOL and abs(out['rh_hug']) < TOL and ua > ub
          and abs(out['dut']) < TOL):
        kind = 'shock'
        pre = lo
        mach = abs(pre[1] - out['speed']) / np.sqrt(G * pre[3] / pre[0])
        out['mach'] = mach
        out['dir'] = '+' if pa > pb else '-'
    elif abs(out['dS']) < TOL and abs(out['rinv']) < TOL and ub > ua and abs(out['dut']) < TOL:
        kind = 'rarefaction'
    else:
        kind = 'NOT A SINGLE WAVE'
    return kind, out


def main():
    allok = True
    for cfg in sorted(CONFIGS):
        q1, q2, q3, q4 = CONFIGS[cfg]['q']
        print('configuration %d  (tend %.2f)' % (cfg, CONFIGS[cfg]['tend']))
        for name, q in (('Q1 UR', q1), ('Q2 UL', q2), ('Q3 LL', q3), ('Q4 LR', q4)):
            print('   %s  rho=%-7g u=%-7g v=%-7g p=%-6g' % ((name,) + tuple(q)))
        faces = (('i21', 'UL|UR', q2, q1, 'x'), ('i34', 'LL|LR', q3, q4, 'x'),
                 ('i32', 'LL|UL', q3, q2, 'y'), ('i41', 'LR|UR', q4, q1, 'y'))
        for key, label, qa, qb, nrm in faces:
            kind, o = analyse(reduce(qa, nrm), reduce(qb, nrm))
            want = EXPECT[cfg][key]
            ok = kind == want
            allok &= ok
            extra = ''
            if kind == 'shock':
                extra = ' speed=%+.4f dir=%s Mach=%.3f' % (o['speed'], o['dir'], o['mach'])
            if kind == 'contact':
                extra = ' slip[ut]=%+.4f rho_b/rho_a=%.4f' % (o['dut'], qb[0] / qa[0])
            print('   %s %s normal %s: %-11s expected %-8s %s%s'
                  % (key, label, nrm, kind, want, 'OK' if ok else 'MISMATCH', extra))
            print('        [p]/pmax=%+.2e [un]=%+.4f [ut]=%+.4f | RH momentum resid=%+.2e '
                  'Hugoniot rho-ratio resid=%+.2e' % (o['dp'], o['dun'], o['dut'],
                                                     o['rh_mom'], o['rh_hug']))
            print('        exact Riemann wave strengths: left %+.2e  contact %+.2e  right %+.2e'
                  % (o['wL'], o['wC'], o['wR']))
        print()
    print('ALL INTERFACES MATCH THE EXPECTED WAVE TYPES' if allok else 'SOME INTERFACES DO NOT MATCH')


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""Read the published curves of Lecoanet et al. (2016, MNRAS 455, 4274; arXiv:1509.03630) out of the vector
paths of the arXiv PDF: dye entropy S(t) (Figs. 3, 11) and L2 of dye error (Figs. 2, 9), S - S_D4096 (Fig. 11 lower panel), Re = 1e5.

  lecoanet_digitize.py <lecoanet.pdf> <out.json>

Axis mapping uses each panel's frame (page coordinates) and its labelled limits; curves are identified by colour."""
import sys, json
import fitz

RED, CORAL, GOLD, GREEN, BLUE, NAVY, BLACK = 'r', 'c', 'g', 'G', 'b', 'n', 'k'
COL = {(0.7, 0.13, 0.13): RED, (1.0, 0.5, 0.31): CORAL, (0.72, 0.53, 0.04): GOLD, (0.13, 0.54, 0.13): GREEN,
       (0.0, 0.4, 1.0): BLUE, (0.1, 0.1, 0.44): NAVY, (0.0, 0.0, 0.0): BLACK}
# page index, frame (x0, x1, ytop, ybottom), t range, y range, log y, colour -> run name, quantity, drho
PANELS = [
    (4, (95.63, 285.43, 351.05, 449.75), (0, 10), None, True, {RED: 'A1024', GOLD: 'A2048', BLACK: 'D512dt', GREEN: 'D512', NAVY: 'D1024'}, 'L2', 0),
    (4, (355.75, 545.78, 351.05, 449.75), (0, 10), (0.05, 0.35), False, {RED: 'A1024', GOLD: 'A2048', GREEN: 'D1024', NAVY: 'D2048'}, 'S', 0),
    (7, (95.53, 287.62, 75.40, 174.10), (0, 9), (1e-4, 1.0), True, {RED: 'A1024', CORAL: 'A2048', GOLD: 'A4096', GREEN: 'A8192', BLUE: 'A16384', NAVY: 'D2048', BLACK: 'D3072'}, 'L2', 1),
    (8, (107.47, 284.70, 389.54, 499.05), (0, 10), (0.1, 0.7), False, {RED: 'A1024', CORAL: 'A4096', GOLD: 'A16384', GREEN: 'D2048', NAVY: 'D4096'}, 'S', 1),
    (8, (107.47, 284.70, 499.05, 553.81), (0, 10), None, False, {RED: 'A1024', CORAL: 'A4096', GOLD: 'A16384', GREEN: 'D2048'}, 'dS', 1),
]
# Fig. 11 lower panel (S - S_D4096): ticks 0.015, 0, -0.015 at y = 510.003, 526.429, 542.856
FIG11B = (526.429, 16.4265, 0.015)
# Fig. 2: major ticks 1e-8 .. 1e-1 at y = 449.745 .. 360.924 (12.6886 pt per decade)
FIG2 = (449.745, 12.6886, -8)


def main():
    doc = fitz.open(sys.argv[1]); out = []
    for pg, (x0, x1, yt, yb), (t0, t1), yr, logy, names, q, dr in PANELS:
        for d in doc[pg].get_drawings():
            c = d.get('color')
            if c is None or len(d['items']) < 7:
                continue
            key = COL.get(tuple(round(v, 2) for v in c)); r = d['rect']
            if key not in names or r.x0 < x0-2 or r.x1 > x1+2 or r.y1 < yt or r.y0 > yb+40 or r.width < 100 \
                    or (q == 'dS') != (r.y0 > 499.0 and pg == 8):
                continue
            pts = []
            for it in d['items']:
                if it[0] == 'l':
                    for p in (it[1], it[2]):
                        if not pts or (abs(pts[-1][0]-p.x) > 1e-6 or abs(pts[-1][1]-p.y) > 1e-6):
                            pts.append((p.x, p.y))
            rows = []
            for px, py in pts:
                if py > yb+1e-3 or py < yt-1e-3:
                    continue                                            # clipped outside the frame
                t = t0+(px-x0)/(x1-x0)*(t1-t0)
                if q == 'dS':
                    y = (FIG11B[0]-py)/FIG11B[1]*FIG11B[2]
                elif q == 'L2' and pg == 4:
                    y = 10**(FIG2[2]+(FIG2[0]-py)/FIG2[1])
                elif logy:
                    y = 10**(__import__('math').log10(yr[0])+(yb-py)/(yb-yt)*__import__('math').log10(yr[1]/yr[0]))
                else:
                    y = yr[0]+(yb-py)/(yb-yt)*(yr[1]-yr[0])
                rows.append((round(t, 5), y))
            if rows:
                out.append(dict(fig={4: 'Fig2' if q == 'L2' else 'Fig3', 7: 'Fig9', 8: 'Fig11'}[pg], quantity=q, drho=dr,
                                run=names[key], points=rows))
    json.dump(out, open(sys.argv[2], 'w'), indent=0)
    for o in out:
        print(o['fig'], o['quantity'], o['drho'], o['run'], len(o['points']), o['points'][:1], o['points'][-1:])


if __name__ == '__main__':
    main()

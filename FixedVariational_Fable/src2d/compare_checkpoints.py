#!/usr/bin/env python3
"""Bitwise comparison of two khout/rtout checkpoint directories.

The weight checkpoint (Exam/NativeU64/gfs_weight_checkpoint.c) is a 64-byte header, raw
696-byte treevorostressrk4particletype records and a 52-byte footer.  Two parts are not
physics and change run to run even with one binary: record bytes 0..7 (`next`, a heap
pointer of the linked list) and header bytes 56..63 (body_fnv64, an FNV checksum that
covers those pointers).  Everything else is compared byte for byte; .dye files are compared raw.

  compare_checkpoints.py DIR_A DIR_B
"""
import sys
from pathlib import Path
import hashlib
import numpy as np

HEADER, RECORD, FOOTER = 64, 696, 52


def masked(path):
    raw = np.fromfile(path, dtype=np.uint8)
    n = (raw.size - HEADER - FOOTER) // RECORD
    assert raw.size == HEADER + n*RECORD + FOOTER, path
    body = raw[HEADER:HEADER+n*RECORD].reshape(n, RECORD).copy()
    body[:, 0:8] = 0
    head = raw[:HEADER].copy()
    head[56:64] = 0
    return raw, np.concatenate([head, body.ravel(), raw[HEADER+n*RECORD:]]), n


def main(a, b):
    a, b = Path(a), Path(b)
    names = sorted(p.name for p in a.glob('*out.*.dat'))
    assert names == sorted(p.name for p in b.glob('*out.*.dat')), 'different checkpoint sets'
    bad = 0
    for name in names:
        ra, ma, n = masked(a/name)
        rb, mb, _ = masked(b/name)
        raw_same = np.array_equal(ra, rb)
        same = np.array_equal(ma, mb)
        digest = hashlib.sha256(ma.tobytes()).hexdigest()[:16]
        print(f'{name}  records={n}  raw_identical={raw_same}  masked_identical={same}  masked_sha256={digest}')
        bad += not same
        dye = Path(str(a/name)+'.dye')
        if dye.exists():
            same = dye.read_bytes() == Path(str(b/name)+'.dye').read_bytes()
            print(f'{name}.dye  identical={same}')
            bad += not same
    print('RESULT', 'IDENTICAL' if not bad else f'{bad} DIFFERENCES')
    return bad


if __name__ == '__main__':
    sys.exit(1 if main(*sys.argv[1:3]) else 0)

#!/usr/bin/env python3
"""Independent checker for van der Waerden W(r,3) > n witnesses.
Method A: pure-Python per-colour set membership over all (a, d).
Method B: numpy vectorised comparison per difference d.
Usage: python3 vdw_check.py FILE [FILE...]
"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

DIGITS = "0123456789abcdefghijklmnopqrstuvwxyz"

def parse(path):
    """Return (n, r, cols list) or raise ValueError with a reason."""
    with open(path) as f:
        text = f.read()
    first, _, rest = text.partition("\n")
    tok = first.split()
    if len(tok) < 2:
        raise ValueError("header too short")
    n, r = int(tok[0]), int(tok[1])
    ks = tok[2:]
    if len(ks) != r or any(k != "3" for k in ks):
        raise ValueError(f"header expects {r} threes, got {ks}")
    body = "".join(rest.split())
    if len(body) != n:
        raise ValueError(f"length {len(body)} != n={n}")
    cols = []
    for i, ch in enumerate(body):
        v = DIGITS.find(ch)
        if v < 0:
            raise ValueError(f"bad char {ch!r} at position {i+1}")
        if v >= r:
            raise ValueError(f"colour {v} >= r={r} at position {i+1}")
        cols.append(v)
    return n, r, cols

def method_a(n, r, cols):
    """Per-colour sets of positions (1-based); try every a in class and every d>=1."""
    classes = [set() for _ in range(r)]
    for i, c in enumerate(cols, start=1):
        classes[c].add(i)
    for c, S in enumerate(classes):
        for a in S:
            d = 1
            while a + 2 * d <= n:
                if (a + d) in S and (a + 2 * d) in S:
                    return (c, a, d)
                d += 1
    return None

def method_b(n, r, cols):
    """numpy: for each d, positions a where col[a]==col[a+d]==col[a+2d]."""
    x = np.asarray(cols, dtype=np.int16)
    for d in range(1, (n - 1) // 2 + 1):
        m = n - 2 * d
        hit = (x[:m] == x[d:d + m]) & (x[:m] == x[2 * d:2 * d + m])
        if hit.any():
            a0 = int(np.argmax(hit))
            return (int(x[a0]), a0 + 1, d)
    return None

def check(path):
    try:
        n, r, cols = parse(path)
    except ValueError as e:
        return None, None, f"FORMAT FAIL: {e}", f"FORMAT FAIL: {e}", None
    ra, rb = method_a(n, r, cols), method_b(n, r, cols)
    fmt = lambda res: "PASS" if res is None else "FAIL AP c=%d a=%d d=%d" % res
    return n, r, fmt(ra), fmt(rb), cols

if __name__ == "__main__":
    for p in sys.argv[1:]:
        n, r, a, b, cols = check(p)
        used = len(set(cols)) if cols else None
        print(f"{p}\tn={n}\tr={r}\tA={a}\tB={b}\tcolours_used={used}")

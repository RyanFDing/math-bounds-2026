"""Minimal shared loader (JSON parsing only). Written independently for review4/sep."""
import json
from fractions import Fraction as F

REC = "/home/user/idea-loop/r12/records/chi14/"


def load(name):
    with open(REC + name) as f:
        return json.load(f)


def fr(s):
    return F(s)


def mat(rows):
    return [[F(x) for x in r] for r in rows]


def qf(G, x, y=None):
    """x^T G y exactly (G Fractions, x,y int/Fraction lists)."""
    if y is None:
        y = x
    n = len(G)
    s = F(0)
    for i in range(n):
        xi = x[i]
        if xi == 0:
            continue
        Gi = G[i]
        t = F(0)
        for j in range(n):
            if y[j]:
                t += Gi[j] * y[j]
        s += xi * t
    return s

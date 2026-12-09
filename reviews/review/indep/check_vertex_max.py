# Exact check of the claimed maximising vertex of P (key vertex_max): exact min over Z^9 of (c-y)G9(c-y),
# the set of minimisers, and comparison with R2_upper.
import sys, json
sys.path.insert(0, '.')
from lattools import *
d = json.load(open('../../prestige-geo/chrom/covrad/outL9/lattice_L9.covrad.json'))
L = Lattice(load_gram('../../prestige-geo/chrom/lattice_28812.json', 9))
G9b = load_gram('../../prestige-geo/chrom/lattice_L9.json')
assert G9b == L.G, 'lattice_L9.json gram != leading 9x9 block of lattice_28812.json'
y = [F(v) for v in d['vertex_max']]
r2, arg = L.exact_min_dist(y)
print('|y|^2 =', L.exact_norm(y))
print('exact min dist^2 =', r2, float(r2), ' claimed', d['R2_upper'], ' equal:', r2 == F(d['R2_upper']))
print('number of nearest lattice points:', len(arg), ' 0 among them:', tuple([0]*9) in arg)
# affine rank of nearest points and whether y is in the interior of their convex hull (local-max test) via LP
import numpy as np
P = np.array(arg, dtype=float)
print('affine rank of nearest points:', np.linalg.matrix_rank(P[1:] - P[0]))
from scipy.optimize import linprog
k = len(arg)
res = linprog(-np.ones(1), A_ub=None, b_ub=None, bounds=None) if False else None
# y = sum lam_i p_i, sum lam = 1, lam >= eps maximise eps
A_eq = np.vstack([P.T, np.ones(k)]); b_eq = np.append([float(v) for v in y], 1)
c = np.zeros(k + 1); c[-1] = -1
A = np.hstack([A_eq, np.zeros((A_eq.shape[0], 1))])
A_ub = np.hstack([-np.eye(k), np.ones((k, 1))])
r = linprog(c, A_ub=A_ub, b_ub=np.zeros(k), A_eq=A, b_eq=b_eq, bounds=[(0, None)] * k + [(None, 1)])
print('max min barycentric weight (>0 means y is interior of conv(nearest) => strict local max):', r.x[-1] if r.success else r.message)

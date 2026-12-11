"""Task 1: identify K12 from basis_zw6, recompute Gram exactly, det, min norm, kissing number, dual quotient."""
import sys, itertools
sys.path.insert(0, '/home/user/idea-loop/review4/cross')
from common import *

G, d = load_gram()
B = d['basis_zw6']
print('construction string:', d['k12_construction'])
# real inner product on Z[w]^6, z_j = x_j + y_j w: Re(z conj z') per coordinate = x x' + y y' - (x y' + y x')/2
def ip(a, b):
    s = F(0)
    for j in range(6):
        x, y, xp, yp = a[2*j], a[2*j+1], b[2*j], b[2*j+1]
        s += x*xp + y*yp - F(x*yp + y*xp, 2)
    return s
GB = [[ip(a, b) for b in B] for a in B]
print('Gram from basis_zw6 == gram:', GB == [[F(x) for x in r] for r in G])
print('det gram =', det_frac(G))
# --- hexacode membership: F4 = Z[w]/2Z[w]; residue of x + y w mod 2 -> (x mod 2, y mod 2) = x + y*w in F4
# F4 elements encoded as pairs (a,b) = a + b w, w^2 = w + 1 in F4 (since w^2 = -1 - w).
def f4mul(p, q):
    a, b = p; c, e = q
    # (a + b w)(c + e w) = ac + (ae+bc) w + be w^2 = (ac+be) + (ae+bc+be) w
    return ((a*c + b*e) % 2, (a*e + b*c + b*e) % 2)
def f4add(p, q): return ((p[0]+q[0]) % 2, (p[1]+q[1]) % 2)
F4 = [(0,0),(1,0),(0,1),(1,1)]
def res(v): return tuple((v[2*j] % 2, v[2*j+1] % 2) for j in range(6))
# Build the F4-span of residues of the basis (K12 is a Z[w]-module, so check closure under w too)
def wmul(v):  # multiply each coordinate by w: (x + y w) w = x w + y w^2 = -y + (x - y) w
    out = []
    for j in range(6):
        x, y = v[2*j], v[2*j+1]; out += [-y, x - y]
    return out
rows = [list(b) for b in B]
# closure: is w*b in the Z-span of B? solve exactly
import fractions
BT = [[F(B[i][k]) for i in range(12)] for k in range(12)]  # columns = basis vectors
Binv = inv_frac([[F(x) for x in r] for r in B])  # rows basis: v = c B  => c = v B^{-1}
def coords(v): return [sum(F(v[k]) * Binv[k][i] for k in range(12)) for i in range(12)]
wclosed = all(all(c.denominator == 1 for c in coords(wmul(b))) for b in B)
print('Z[w]-module (w*basis in lattice):', wclosed)
print('det(basis_zw6 integer matrix) =', det_frac(B), '-> index in Z[w]^6 =', abs(det_frac(B)))
# residue code C = image of lattice mod 2 Z[w]^6 (as F4-vectors); lattice contains 2 Z[w]^6 ?
twoZ = all(all(c.denominator == 1 for c in coords([2 if k == i else 0 for k in range(12)])) for i in range(12))
print('lattice contains 2 Z[w]^6:', twoZ)
# span of residues over F2 (as 12-bit vectors); size
def addv(a, b): return tuple(f4add(x, y) for x, y in zip(a, b))
code = {tuple([(0,0)]*6)}
for b in B:
    r = res(b); new = set(code)
    for c in code: new.add(addv(c, r))
    code = new
    # closure under F2-span (repeat)
code_list = set()
frontier = set(code)
while True:
    new = {addv(a, res(b)) for a in frontier for b in B} | frontier
    if new == frontier: break
    frontier = new
code = frontier
print('|residue code| =', len(code))
# closed under multiplication by w (F4-linear)?
def f4scal(s, c): return tuple(f4mul(s, x) for x in c)
print('residue code F4-linear:', all(f4scal((0,1), c) in code for c in code))
wt = {}
for c in code:
    k = sum(1 for x in c if x != (0,0)); wt[k] = wt.get(k, 0) + 1
print('weight distribution of residue code:', sorted(wt.items()))
# compare with hexacode: standard generator (1,0,0,1,w,w),(0,1,0,1,wb,wb)... rather: check the code is self-dual for the hermitian form
# and has min weight 4 with 45 weight-4 words: these determine the hexacode uniquely up to equivalence [MacWilliams-Sloane].
def conj(x):  # Frobenius x -> x^2 in F4
    return f4mul(x, x)
def herm(a, b):
    s = (0,0)
    for x, y in zip(a, b): s = f4add(s, f4mul(x, conj(y)))
    return s
print('hermitian self-orthogonal:', all(herm(a, b) == (0,0) for a in code for b in code))
# min norm, kissing number via exact enumeration at z = 0
E = Enum(G)
pts = E.exact([F(0)]*12, F(6))
cnt = {}
for u, q in pts:
    cnt[q] = cnt.get(q, 0) + 1
print('norm counts up to 6:', sorted((str(k), v) for k, v in cnt.items()))
# dual quotient: Smith normal form of G
def snf_diag(M):
    A = [list(map(int, r)) for r in M]; n = len(A); diag = []
    for t in range(n):
        # find smallest nonzero
        while True:
            nz = [(abs(A[i][j]), i, j) for i in range(t, n) for j in range(t, n) if A[i][j]]
            if not nz: return diag + [0]*(n - t)
            _, i, j = min(nz)
            A[t], A[i] = A[i], A[t]
            for r in A: r[t], r[j] = r[j], r[t]
            p = A[t][t]; done = True
            for i in range(t+1, n):
                q = A[i][t] // p
                for c in range(t, n): A[i][c] -= q * A[t][c]
                if A[i][t]: done = False
            for j in range(t+1, n):
                q = A[t][j] // p
                for r in range(t, n): A[r][j] -= q * A[r][t]
                if A[t][j]: done = False
            if done:
                bad = [(i, j) for i in range(t+1, n) for j in range(t+1, n) if A[i][j] % p]
                if bad:
                    i, j = bad[0]
                    for c in range(t, n): A[t][c] += A[i][c]
                    continue
                diag.append(abs(p)); break
    return diag
print('Smith invariants of gram (K12*/K12):', snf_diag(G))
# 3-modularity check: is sqrt(3) K12* isometric-ish: 3 G^{-1} integral with same det
Gi = inv_frac(G)
print('3*G^{-1} integral:', all((3*x).denominator == 1 for r in Gi for x in r), ' det(3G^-1)=', det_frac([[3*x for x in r] for r in Gi]))

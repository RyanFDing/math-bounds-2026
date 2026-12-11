"""Check a (v,k,t) covering: python3 -I verify_cover.py FILE v k t [size]. Prints VALID or INVALID: reason."""
import sys
from itertools import combinations
from math import comb
def check(path, v, k, t):
    blocks = [tuple(sorted(map(int, l.split()))) for l in open(path) if l.strip()]
    for b in blocks:
        if len(b) != k or len(set(b)) != k: return f"block size {b}"
        if b[0] < 1 or b[-1] > v: return f"point out of 1..{v}: {b}"
    if len(set(blocks)) != len(blocks): return "repeated block"
    seen = set()
    for b in blocks: seen.update(combinations(b, t))
    if len(seen) != comb(v, t): return f"{comb(v, t) - len(seen)} t-subsets uncovered"
    return len(blocks)
if __name__ == "__main__":
    f, v, k, t = sys.argv[1], *map(int, sys.argv[2:5])
    r = check(f, v, k, t)
    if isinstance(r, str): print("INVALID:", r); sys.exit(1)
    if len(sys.argv) > 5 and r != int(sys.argv[5]): print("INVALID: size", r); sys.exit(1)
    print("VALID", r)

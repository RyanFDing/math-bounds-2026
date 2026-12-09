import json, glob, math
S = json.load(open('../sota2/sota_all.json'))
H = {}
for f in glob.glob('h*.jsonl'):
    for l in open(f):
        r = json.loads(l); k = (r['d'], r['N'])
        if k not in H or r['mu'] < H[k]['mu']: H[k] = r
def lb(d, n, v):
    b = math.sqrt(max(0, (n-d)/(d*(n-1))))
    if n > d*d: b = max(b, 1/math.sqrt(d), math.sqrt((2*n-d*(d+1))/((d+1)*(n-d))))
    return max(b, v.get('lower') or 0)
rows = []
for k, v in S.items():
    d, n = map(int, k.split('x'))
    if v['sota'] is None or d not in range(3, 9): continue
    best = (9, '')
    for (dd, N), r in H.items():
        if dd != d: continue
        if N >= n and r['mu'] < best[0]: best = (r['mu'], f"H{N}{r['group']}" + ("" if N == n else f"-del{N-n}"))
        if N + d >= n and N < n and max(r['mu'], 1/math.sqrt(d)) < best[0]: best = (max(r['mu'], 1/math.sqrt(d)), f"H{N}{r['group']}+I" + ("" if N+d == n else f"-del{N+d-n}"))
    b = lb(d, n, v)
    rows.append(((v['sota']-best[0])/(v['sota']-b) if v['sota'] > b+1e-9 else -9, k, v['sota'], best, b))
rows.sort(reverse=True)
for r in rows[:25]: print(f"{r[1]:6s} sota={r[2]:.8f} harm={r[3][0]:.8f} {r[3][1]:24s} bound={r[4]:.6f} share={100*r[0]:.1f}%")

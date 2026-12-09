import json, math
def bounds(d,n):
    b={}
    b['welch']=math.sqrt(max(0,(n-d)/(d*(n-1))))
    if n>d*d: b['orth']=1/math.sqrt(d)
    if n>d*d: b['lev']=math.sqrt(max(0,(2*n-d*(d+1))/((d+1)*(n-d))))
    return b
S=json.load(open('sota_all.json'))
rows=[]
for k,v in S.items():
    d,n=map(int,k.split('x'))
    if not(3<=d<=8) or v['sota'] is None: continue
    b=bounds(d,n); lb=max(b.values()); 
    rows.append((v['sota']-lb, k, v['sota'], lb, v.get('lower'), v.get('creator'), v['sota_src'].split(':')[0]))
rows.sort(reverse=True)
for r in rows[:70]: print(f"{r[1]:6s} gap={r[0]:.5f} sota={r[2]:.8f} lb={r[3]:.8f} board_lb={r[4]} cr={r[5]} src={r[6]}")

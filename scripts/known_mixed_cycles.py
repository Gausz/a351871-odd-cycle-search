from math import gcd
import json
def step(x,y):
    g=gcd(x,y); return y,g+(x+y)//g
def cycle_from(x,y,maxsteps,bitcap=200):
    seen={}; s=(x,y)
    for i in range(maxsteps):
        if s in seen: break
        if s[1].bit_length()>bitcap: return None
        seen[s]=i; s=step(*s)
    else: return None
    start=s; st=[]; w=[]
    while True:
        st.append(s); w.append(gcd(*s)); s=step(*s)
        if s==start: break
    i=min(range(len(st)),key=lambda j: (st[j][0],st[j][1]))
    return st[i], w[i:]+w[:i]
cyc={}
for seed in [(1,2),(52,378),(264,1037),(542,6017),(27,32)]:
    r=cycle_from(*seed,100000)
    if r: cyc[tuple(r[0])]=r[1]
for x in range(1,80):
    for y in range(1,80):
        if x%2 and y%2: continue
        r=cycle_from(x,y,6000,120)
        if r: cyc.setdefault(tuple(r[0]),r[1])
out=[]
for s,w in sorted(cyc.items(),key=lambda t:len(t[1])):
    out.append(dict(state=[str(s[0]),str(s[1])],period=len(w),word=w))
    print(len(w), s if len(w)<40 else '…', w if len(w)<=12 else f'{sum(g>1 for g in w)} drops, distinct gcds {sorted(set(w))[:10]}')
json.dump(out,open('known_cycles.json','w'))

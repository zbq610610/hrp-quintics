import numpy as np, json
exec(open('k2tab.py').read().split("cs=np.linspace(-0.99")[0])
cands={}
for s in (1,-1):
  for ps in (-1,1):
    S=set()
    for c in np.linspace(-0.99,0.99,397):
        L=[G for G,_ in GL if ok(G,c,s,ps)]
        S|={str(x) for x in sorted(L,key=len)[:3]}
    cands[(s,ps)]=[json.loads(x) for x in S]
def valid(G,lo,hi,s,ps): return all(ok(G,c,s,ps) for c in np.linspace(lo-0.002,hi+0.002,60))
secs=[]
def place(s,ps,lo,hi,depth=0):
    good=[G for G in cands[(s,ps)] if valid(G,lo,hi,s,ps)]
    if good: secs.append([s,round(lo,5),round(hi,5),ps,min(good,key=len)]); return
    if depth>4: secs.append([s,round(lo,5),round(hi,5),ps,None]); return
    m=(lo+hi)/2; place(s,ps,lo,m,depth+1); place(s,ps,m,hi,depth+1)
for s in (1,-1):
  for ps in (-1,1):
    e=np.linspace(-0.95,0.95,39)
    for a,b in zip(e[:-1],e[1:]): place(s,ps,a,b)
print(len(secs),'none:',sum(1 for x in secs if x[4] is None))
json.dump(secs,open('tbrsecs.json','w'))

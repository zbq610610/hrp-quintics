import numpy as np, json
exec(open('tbr.py').read().split("rng=np.random")[0])
def ok(G,c,s,ps):
    g=np.array(G[::-1],float); d=len(G)-1
    C0=np.array([-1,1+2*c,-(1+2*c),1.0]); D=np.convolve(g,C0)   # low->high, deg d+3
    if np.any(np.abs(D[1:d+3])>=1): return False
    D2=D[d+2]; D1=D[d+1]; B=1/(2*(1-c))
    if s==-1:
        if ps>0 and not (D2<0 or (D2==0)): return False
        if ps<0 and not (D2>0 or (D2==0)): return False
        return D1<B
    else:
        if ps>0 and not (D2>=0): return False
        if ps<0 and not (D2<=0): return False
        return D1>-B
cs=np.linspace(-0.99,0.99,199)
for s in (1,-1):
  for ps in (-1,1):
    cov=[ [str(G) for G,_ in GL if ok(G,c,s,ps)] for c in cs]
    miss=[round(c,3) for c,L in zip(cs,cov) if not L]
    # greedy intervals
    print('s',s,'Pside',ps,'uncovered c:',miss[:12],'... count',len(miss))
    simple=[min(L,key=len) if L else None for L in cov]
    runs=[];prev=None
    for c,g in zip(cs,simple):
        if g!=prev: runs.append((round(c,3),g)); prev=g
    print('   ',runs[:14])
print('==== exact-ish validity intervals (grid 1e-4)')
cs=np.linspace(-0.9999,0.9999,19999)
tab={}
for s in (1,-1):
  for ps in (-1,1):
    cands={}
    for c in np.linspace(-0.99,0.99,199):
        L=[G for G,_ in GL if ok(G,c,s,ps)]
        if L: g=min(L,key=len); cands[str(g)]=g
    lines=[]
    for k,G in cands.items():
        v=np.array([ok(G,c,s,ps) for c in cs]); 
        iv=[];st=None
        for c,b in zip(cs,v):
            if b and st is None: st=c
            if not b and st is not None: iv.append((round(st,4),round(prev,4))); st=None
            prev=c
        if st is not None: iv.append((round(st,4),round(prev,4)))
        lines.append((k,iv))
    tab[(s,ps)]=lines
    print('s',s,'P',ps); [print('   ',k,iv) for k,iv in lines]

import itertools, numpy as np, sys
from math import comb
from collections import deque

def expanding(coeffs):  # coeffs: [1,a4,a3,a2,a1,a0] high->low
    r=np.roots(coeffs); return np.all(np.abs(r)>1+1e-9), r

def hrp(coeffs, q, maxstates=2_000_000):
    d=len(coeffs)-1
    a=[-c for c in coeffs[1:]][::-1]  # alpha^d = sum a_i alpha^i, i=0..d-1
    r=np.roots(coeffs)
    # embedding: z = sum z_i alpha^i -> sigma_j(z)
    V=np.array([[rj**i for i in range(d)] for rj in r])
    bound=np.array([q/(abs(rj)-1) for rj in r])+1e-6
    def mul(z):  # alpha*z
        top=z[-1]; nz=[0]+list(z[:-1])
        return tuple(nz[i]+top*a[i] for i in range(d))
    start=tuple([1]+[0]*(d-1)); zero=tuple([0]*d)
    seen={start}; dq=deque([start])
    while dq:
        z=dq.popleft(); az=mul(z)
        for b in range(-q,q+1):
            w=(az[0]-b,)+az[1:]
            if w==zero: return True,len(seen)
            if w in seen: continue
            if np.all(np.abs(V@np.array(w,dtype=float))<=bound):
                seen.add(w); dq.append(w)
                if len(seen)>maxstates: return None,len(seen)
    return False,len(seen)

d=int(sys.argv[1]); q=int(sys.argv[2])
cnt=0; fails=[]
rng=[range(-comb(d,k)*q, comb(d,k)*q+1) for k in range(1,d)]
for mid in itertools.product(*rng):
    for a0 in (q,-q):
        c=[1,*mid,a0]
        ok,_=expanding(c)
        if not ok: continue
        cnt+=1
        res,n=hrp(c,q)
        if res is not True: fails.append((c,res,n))
print("degree",d,"q",q,"expanding polys",cnt,"non-HRP/undecided",len(fails))
for f in fails[:20]: print(f)

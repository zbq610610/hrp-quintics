import itertools, numpy as np, sys, time, json
from math import comb
from collections import deque
from multiprocessing import Pool

def hrp(coeffs, q, maxstates=20_000_000):
    """coeffs high->low, monic. Returns (True, h) where h = f*g monic, coeffs high->low, or (False/None, nstates)."""
    d=len(coeffs)-1
    a=[-c for c in coeffs[1:]][::-1]
    r=np.roots(coeffs)
    V=np.array([[rj**i for i in range(d)] for rj in r])
    bound=np.array([q/(abs(rj)-1) for rj in r])+1e-7
    def mul(z):
        top=z[-1]; return tuple(([0]+list(z[:-1]))[i]+top*a[i] for i in range(d))
    start=tuple([1]+[0]*(d-1))
    targets={tuple([q]+[0]*(d-1)):-q, tuple([-q]+[0]*(d-1)):q}
    parent={start:None}; dq=deque([start])
    while dq:
        z=dq.popleft(); az=mul(z)
        if az in targets:
            digits=[targets[az]]; w=z
            while parent[w] is not None:
                pz,b=parent[w]; digits.append(b); w=pz
            # h = x^k + sum b x^i + c0 ; digits collected from low to high (excluding leading 1)
            return True, [1]+digits[1:][::-1]+[digits[0]] if False else [1]+list(reversed(digits[1:]))+[digits[0]]
        for b in range(-(q-1),q):
            w=(az[0]-b,)+az[1:]
            if w in parent: continue
            if np.all(np.abs(V@np.array(w,dtype=float))<=bound):
                parent[w]=(z,-b); dq.append(w)
                if len(parent)>maxstates: return None,len(parent)
    return False,len(parent)

def polydiv_exact(h,f):
    h=list(h); g=[]
    while len(h)>=len(f):
        c=h[0]; g.append(c)
        for i in range(len(f)): h[i]-=c*f[i]
        h.pop(0)
    assert all(x==0 for x in h), "not exact"
    return g

def work(args):
    d,q,a1st=args
    rng=[np.arange(-comb(d,k)*q, comb(d,k)*q+1) for k in range(2,d)]
    grid=np.array(np.meshgrid(*rng,indexing='ij')).reshape(d-2,-1).T
    out=[]
    for a0 in (q,-q):
        C=np.hstack([np.full((len(grid),1),a1st),grid,np.full((len(grid),1),a0)]).astype(float)
        n=len(C); M=np.zeros((n,d,d)); M[:,0,:]=-C
        for i in range(1,d): M[:,i,i-1]=1
        ev=np.linalg.eigvals(M)
        mask=np.all(np.abs(ev)>1+1e-9,axis=1)
        for c in C[mask].astype(int).tolist():
            f=[1]+c
            if all(abs(x)<=q-1 for x in c[:-1]): out.append((f,'trivial',[1])); continue
            res,h=hrp(f,q)
            if res is True:
                g=polydiv_exact(h,f); out.append((f,'ok',g))
            else: out.append((f,str(res),h))
    return out

if __name__=='__main__':
    d=int(sys.argv[1]); q=int(sys.argv[2]); t0=time.time()
    tasks=[(d,q,a) for a in range(0, comb(d,1)*q+1)]   # symmetry x->-x: a_{d-1}>=0
    with Pool() as p: res=[r for chunk in p.map(work,tasks) for r in chunk]
    fails=[r for r in res if r[1] not in ('ok','trivial')]
    ntriv=sum(r[1]=='trivial' for r in res)
    with open(f'd{d}_q{q}.json','w') as fh: json.dump(res,fh)
    print(json.dumps(dict(d=d,q=q,expanding_up_to_sym=len(res),trivial=ntriv,fails=len(fails),secs=round(time.time()-t0,1))),flush=True)
    for f in fails[:50]: print("FAIL",f,flush=True)

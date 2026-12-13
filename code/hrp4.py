# exhaustive d=5 check: fast filter by fixed multiplier set G*, BFS only on leftovers
import sys,json,time,numpy as np
from math import comb
from multiprocessing import Pool
sys_argv=sys.argv[:]; sys.argv=[sys.argv[0]]
from hrp3 import hrp, polydiv_exact
G=json.load(open('cover_G.json'))
def neg(g): n=len(g)-1; return [c*(-1)**(n-i) for i,c in enumerate(g)]
G=G+[neg(g) for g in G]
d=5
def work(args):
    q,a4=args
    rng=[np.arange(-comb(d,k)*q, comb(d,k)*q+1) for k in range(2,d)]
    grid=np.array(np.meshgrid(*rng,indexing='ij')).reshape(d-2,-1).T
    n_exp=0; left=[]
    for a0 in (q,-q):
        for s in range(0,len(grid),1_000_000):
            Gd=grid[s:s+1_000_000]
            C=np.hstack([np.full((len(Gd),1),a4),Gd,np.full((len(Gd),1),a0)])
            M=np.zeros((len(C),d,d)); M[:,0,:]=-C
            for i in range(1,d): M[:,i,i-1]=1
            E=C[np.all(np.abs(np.linalg.eigvals(M))>1+1e-9,axis=1)]
            n_exp+=len(E)
            F=np.hstack([np.ones((len(E),1),int),E]); ok=np.zeros(len(F),bool)
            for g in G:
                H=np.zeros((len(F),6+len(g)-1),int)
                for j,c in enumerate(g): H[:,j:j+6]+=c*F
                ok|=np.all(np.abs(H[:,1:-1])<=q-1,axis=1)
            left+=F[~ok].tolist()
    res=[]
    for f in left:
        r,h=hrp(f,q,maxstates=10_000_000)
        res.append((f,str(r),polydiv_exact(h,f) if r is True else h))
    return n_exp,res
if __name__=='__main__':
    q=int(sys_argv[1]); lo,hi=int(sys_argv[2]),int(sys_argv[3]); t0=time.time()
    with Pool(4) as p: out=p.map(work,[(q,a) for a in range(lo,hi+1)])
    n=sum(o[0] for o in out); ex=[r for o in out for r in o[1]]
    fails=[r for r in ex if r[1]!='True']
    fn=f'exc_q{q}_{lo}_{hi}.json'; json.dump(dict(q=q,lo=lo,hi=hi,expanding=n,exceptions=ex),open(fn,'w'))
    print(json.dumps(dict(q=q,a4=[lo,hi],expanding=n,outside_Gstar=len(ex),fails=len(fails),secs=round(time.time()-t0,1))),flush=True)
    for f in fails: print('FAIL',f)

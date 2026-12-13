import json,sys,numpy as np,os,time,random,multiprocessing as mp,z3
os.environ.setdefault('Q1','1000'); sys.path.insert(0,'/root/work')
import cellbnb3 as C
from fractions import Fraction as Fr
from hurwitz import hurwitz_conditions, mobius_coeffs
d=5; Q1=int(os.environ['Q1']); QMIN=int(os.environ.get('QMIN',os.environ['Q1'])); QMAX=int(os.environ.get('QMAX','0'))
def leftovers(cell,LEV):
    s,box=cell[0],cell[1]
    lo=np.array([[float(Fr(l)) for l,h in box]+[0.0]]); hi=np.array([[float(Fr(h)) for l,h in box]+[C.E]])
    for lev in range(LEV):
        N=len(lo); L=np.hstack([np.full((N,1),float(s)),lo]); H=np.hstack([np.full((N,1),float(s)),hi])
        cov=C.covered(L,H); ne=np.zeros(N,bool); idx=np.where(~cov)[0]
        if len(idx): ne[idx[C.nonexp(L[idx],H[idx])]]=True
        keep=~cov&~ne; lo,hi=lo[keep],hi[keep]
        if len(lo)==0: return lo,hi
        w=hi-lo; k=np.argmax(w[:,:d-1]/np.array([5,10,10,5]),1); r=np.arange(len(lo)); mid=(lo[r,k]+hi[r,k])/2
        lo2=lo.copy(); hi2=hi.copy(); hi[r,k]=mid; lo2[r,k]=mid; lo=np.vstack([lo,lo2]); hi=np.vstack([hi,hi2])
    return lo,hi
def bestg(s,l,h,k=3):
    c=(l+h)/2; phi=np.r_[s,c[:4]]; sc=[]
    for g in C.GG:
        gl=np.array(g[::-1],float)
        if abs(gl[0])!=1: continue
        sc.append((np.max(np.abs(np.convolve(gl,phi)[1:])),g))
    sc.sort(key=lambda x:x[0]); return [g for _,g in sc[:k]]
def z3box(args):
    s,l,h,tmo=args[:4]; K=args[4] if len(args)>4 else 3
    a=[z3.Real(f'a{i}') for i in range(1,5)]; q=z3.Real('q')
    S=z3.SolverFor('QF_NRA'); S.set('timeout',tmo)
    S.add(q>=QMIN)
    if QMAX: S.add(q<=QMAX)
    for i in range(4):
        lo=Fr(l[i]).limit_denominator(1<<24); hi=Fr(h[i]).limit_denominator(1<<24)
        lo=min(lo,Fr(l[i])); 
        S.add(a[i]>=z3.RealVal(str(Fr(int(np.floor(l[i]*2**24)),2**24)))*q, a[i]<=z3.RealVal(str(Fr(int(np.ceil(h[i]*2**24)),2**24)))*q)
    coef=[s*q]+a+[z3.RealVal(1)]
    P=[z3.simplify(s*x) for x in mobius_coeffs(coef,d,None,None,None)]
    for x in P: S.add(x>0)
    for c in hurwitz_conditions(P): S.add(z3.simplify(c)>0)
    for g in bestg(s,l,h,K):
        gl=g[::-1]; L=len(gl); v=[]
        for m in range(1,d+L-1):
            e=sum(gl[j]*coef[m-j] for j in range(L) if 0<=m-j<=d); v.append(z3.Or(e>=q-1,e<=-(q-1)))
        S.add(z3.Or(*v))
    return str(S.check())
if __name__=='__main__':
    T=[c for c in json.load(open('st9_d5.json'))['todo'] if not (len(c)>2 and c[2])]
    random.seed(4); cell=random.sample(T,1)[0]; LEV=int(sys.argv[1])
    t0=time.time(); lo,hi=leftovers(cell,LEV); print('leftover boxes',len(lo),round(time.time()-t0),flush=True)
    idx=np.arange(len(lo)) if len(lo)<=400 else np.random.default_rng(0).choice(len(lo),400,replace=False)
    with mp.Pool(4) as p: R=p.map(z3box,[(cell[0],lo[i],hi[i],5000) for i in idx])
    import collections; print(collections.Counter(R),round(time.time()-t0))

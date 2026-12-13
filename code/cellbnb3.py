# For each pending z3 cell: subdivide in (t1..t4, eps in [0,1/Q0]) and certify subboxes as covered (linear, exact)
# or non-expanding (Rouche on origin circle), or infeasible w.r.t. extras (s f(+-1) constraints). Leftovers -> new z3 cells.
import json,sys,time,numpy as np
from fractions import Fraction as Fr
from multiprocessing import Pool
import os; d=5; Q1=int(os.environ.get('Q1','1000')); E=1.0/Q1
G=json.load(open('G_d5b.json')); neg=lambda g:[c*(-1)**i for i,c in enumerate(g)]
GG=G+[neg(g) for g in G]
TH=np.exp(1j*np.linspace(0,2*np.pi,513)[:-1])
def covered(L,H):
    ok=np.zeros(len(L),bool)
    for g in GG:
        gl=np.array(g[::-1],float); good=np.ones(len(L),bool)
        for m in range(1,d+len(gl)-1):
            clo=np.zeros(len(L)); chi=np.zeros(len(L))
            for j,gj in enumerate(gl):
                k=m-j
                if 0<=k<=d and gj!=0:
                    a,b=gj*L[:,k],gj*H[:,k]; clo+=np.minimum(a,b); chi+=np.maximum(a,b)
            good&=(chi+H[:,d]<=1-1e-9)&(-clo+H[:,d]<=1-1e-9)
        ok|=good
    return ok
def nonexp(L,H):
    C=(L+H)/2; W=(H-L)/2; N=len(C)
    lead=C[:,-1]; safe=np.abs(lead)>1e-12
    M=np.zeros((N,d,d)); M[:,0,:]=-(C[:,:-1][:,::-1])/np.where(safe,lead,1)[:,None]
    for i in range(1,d): M[:,i,i-1]=1
    A=np.sort(np.abs(np.linalg.eigvals(M)),1)
    inner=np.where(A<1,A,-1).max(1); outer=np.where(A>=1,A,np.inf).min(1)
    rho=np.where(inner>=0,0.5*(inner+np.minimum(outer,1.0)),0.5)
    Z=rho[:,None]*TH[None,:]; P=np.zeros(Z.shape,complex)
    for i in range(d,-1,-1): P=P*Z+C[:,i][:,None]
    lip=sum(i*np.abs(C[:,i])*rho**(i-1) for i in range(1,d+1))*rho*2*np.pi/512/2
    pert=sum(W[:,i]*rho**i for i in range(d+1))
    return safe&(inner>=0)&(np.abs(P).min(1)-lip>pert*1.01+1e-9)
def extras_infeasible(s,L,H,extras):
    bad=np.zeros(len(L),bool)
    for which,op,val in extras:
        sg=np.array([1]*(d+1),float) if which=='p1' else np.array([(-1)**i for i in range(d+1)],float)
        # s*p(+-1) over box (coeffs index 0..d, index d is eps) ; constraint s*p = val*eps or >= val*eps
        lo=np.zeros(len(L)); hi=np.zeros(len(L))
        for i in range(d+1):
            c=s*sg[i]; a,b=c*L[:,i],c*H[:,i]; lo+=np.minimum(a,b); hi+=np.maximum(a,b)
        elo,ehi=L[:,d],H[:,d]
        if op=='eq': bad|=(hi<val*elo-1e-12)|(lo>val*ehi+1e-12)
        else: bad|=(hi<val*elo-1e-12)
    return bad
def run(cell, maxlev=16, maxleft=3000):
    s,box=cell[0],cell[1]; extras=cell[2] if len(cell)>2 else []
    lo=np.array([[float(Fr(l)) for l,h in box]+[0.0]]); hi=np.array([[float(Fr(h)) for l,h in box]+[E]])
    for lev in range(maxlev+1):
        N=len(lo); L=np.hstack([np.full((N,1),float(s)),lo]); H=np.hstack([np.full((N,1),float(s)),hi])
        keep=~extras_infeasible(s,L,H,extras)
        idx=np.where(keep)[0]; keep[idx[covered(L[idx],H[idx])]]=False
        idx=np.where(keep)[0]
        if len(idx): keep[idx[nonexp(L[idx],H[idx])]]=False
        lo,hi=lo[keep],hi[keep]
        if len(lo)==0 or lev==maxlev or len(lo)>maxleft: break
        w=hi-lo; w[:,d-1]*=8; k=np.argmax(w[:,:d-1]/np.array([5,10,10,5]),1)  # split t only (eps kept unless needed)
        r=np.arange(len(lo)); mid=(lo[r,k]+hi[r,k])/2
        lo2=lo.copy(); hi2=hi.copy(); hi[r,k]=mid; lo2[r,k]=mid
        lo=np.vstack([lo,lo2]); hi=np.vstack([hi,hi2])
    if len(lo)>0: return [cell]
    # leftovers -> rational boxes (t only), dedupe by t-box
    out=[]; seen=set()
    for l,h in zip(lo,hi):
        b=tuple((str(Fr(x).limit_denominator(1<<20)),str(Fr(y).limit_denominator(1<<20))) for x,y in zip(l[:d-1],h[:d-1]))
        if b in seen: continue
        seen.add(b); out.append([s,[list(x) for x in b],extras])
    return out
if __name__=='__main__':
    st=json.load(open(sys.argv[1])); budget=float(sys.argv[2])
    todo=st['todo']; new=[]; t0=time.time(); i=0; closed=0
    with Pool(4) as P:
        while i<len(todo) and time.time()-t0<budget:
            batch=todo[i:i+16]; i+=16
            for res in P.map(run,batch):
                if not res: closed+=1
                new+=res
            print(f'processed {i}/{len(todo)} closed {closed} leftovers {len(new)} t {time.time()-t0:.0f}',flush=True)
    st['todo']=new+todo[i:]; st['done']+=closed
    json.dump(st,open(sys.argv[1],'w'))

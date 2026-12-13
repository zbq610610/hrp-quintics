# vectorized level-wise branch & bound (pilot, floats). vars: t_1..t_{d-1}; eps in [0,1/Q0] kept whole.
import numpy as np, json, sys, time
from math import comb
d=int(sys.argv[1]); G=json.load(open(sys.argv[2])); Q0=int(sys.argv[3]); s=int(sys.argv[4]); maxlev=int(sys.argv[5]); delta=float(sys.argv[6])
neg=lambda g:[c*(-1)**(len(g)-1-i) for i,c in enumerate(g)]
GG=G+[neg(g) for g in G]
E=1.0/Q0
def coef_bounds(lo,hi):
    # coefficient intervals low->high: [s, t1..t_{d-1}, eps]
    N=len(lo)
    L=np.hstack([np.full((N,1),s,float),lo]); H=np.hstack([np.full((N,1),s,float),hi])
    return L,H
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
            good&=(chi+H[:,d]<=1+1e-12)&(-clo+H[:,d]<=1+1e-12)
        ok|=good
    return ok
def imul(a0,a1,b0,b1):
    p=np.stack([a0*b0,a0*b1,a1*b0,a1*b1]); return p.min(0),p.max(0)
def nonexp_interval(L,H):
    pl=[L[:,i] for i in range(d+1)]; ph=[H[:,i] for i in range(d+1)]
    res=np.zeros(len(L),bool)
    while len(pl)>1:
        A0=np.where(pl[0]>=0,pl[0],np.where(ph[0]<=0,-ph[0],0)); A1=np.maximum(np.abs(pl[0]),np.abs(ph[0]))
        B0=np.where(pl[-1]>=0,pl[-1],np.where(ph[-1]<=0,-ph[-1],0))
        res|=(A1<=B0)
        n=len(pl)-1; nl=[];nh=[]
        for i in range(n):
            x0,x1=imul(pl[0],ph[0],pl[i],ph[i]); y0,y1=imul(pl[-1],ph[-1],pl[n-i],ph[n-i])
            nl.append(x0-y1); nh.append(x1-y0)
        pl,ph=nl,nh
    return res
th=np.exp(1j*np.linspace(0,2*np.pi,97)[:-1])
TH=np.exp(1j*np.linspace(0,2*np.pi,513)[:-1])
def nonexp_rouche(L,H):
    # Rouche on origin-centred circle |z|=rho<1 enclosing the roots of the centre poly that lie inside the unit disk
    C=(L+H)/2; W=(H-L)/2; N=len(C)
    if N==0: return np.zeros(0,bool)
    lead=C[:,-1]; safe=np.abs(lead)>1e-12
    M=np.zeros((N,d,d)); M[:,0,:]=-(C[:,:-1][:,::-1])/np.where(safe,lead,1)[:,None]
    for i in range(1,d): M[:,i,i-1]=1
    A=np.sort(np.abs(np.linalg.eigvals(M)),1)
    inner=np.where(A<1,A,-1).max(1); outer=np.where(A>=1,A,np.inf).min(1)
    rho=0.5*(inner+np.minimum(outer,1.0))
    cand=safe&(inner>=0)
    rho=np.where(cand,rho,0.5)
    Z=rho[:,None]*TH[None,:]
    P=np.zeros(Z.shape,complex)
    for i in range(d,-1,-1): P=P*Z+C[:,i][:,None]
    lip=sum(i*np.abs(C[:,i])*rho**(i-1) for i in range(1,d+1))*rho*2*np.pi/512/2
    pert=sum(W[:,i]*rho**i for i in range(d+1))
    return cand&(np.abs(P).min(1)-lip>pert)
lo=np.array([[-comb(d,i+1) for i in range(d-1)]+[0.0]],float); hi=np.array([[comb(d,i+1) for i in range(d-1)]+[E]],float); lo[0,d-2]=0.0
import os
if len(sys.argv)>7 and os.path.exists(sys.argv[7]):
    lo,hi=np.load(sys.argv[7]); print('resumed',len(lo),flush=True)
budget=float(sys.argv[8]) if len(sys.argv)>8 else 1e9
t0=time.time(); stats=[]
for lev in range(maxlev+1):
    L,H=coef_bounds(lo,hi)
    p1lo=L.sum(1); p1hi=H.sum(1)
    sg=np.array([(-1)**i for i in range(d+1)],float)
    pmlo=np.where(sg>0,L,-H).sum(1); pmhi=np.where(sg>0,H,-L).sum(1)
    small=(hi-lo)[:,:d-1].max(1)<=0.04
    B=small&(((p1hi>-delta)&(p1lo<delta))|((pmhi>-delta)&(pmlo<delta)))
    keep=~B
    cv=np.zeros(len(lo),bool); cv[keep]=covered(L[keep],H[keep]); keep&=~cv
    ne=np.zeros(len(lo),bool); ne[keep]=nonexp_interval(L[keep],H[keep]); keep&=~ne
    idx=np.where(keep)[0]
    for c0 in range(0,len(idx),40000):
        ii=idx[c0:c0+40000]; r=nonexp_rouche(L[ii],H[ii]); ne[ii[r]]=True; keep[ii[r]]=False
    stats.append(dict(lev=lev,boxes=len(lo),caseB=int(B.sum()),covered=int(cv.sum()),nonexp=int(ne.sum()),open=int(keep.sum())))
    print(json.dumps(stats[-1]),round(time.time()-t0,1),flush=True)
    if keep.sum()==0 or lev==maxlev or time.time()-t0>budget: break
    lo,hi=lo[keep],hi[keep]
    w=hi-lo; w[:,d-1]*=8*Q0/40.0; k=np.argmax(w,1); mid=(lo[np.arange(len(lo)),k]+hi[np.arange(len(lo)),k])/2
    lo2=lo.copy(); hi2=hi.copy(); hi[np.arange(len(lo)),k]=mid; lo2[np.arange(len(lo)),k]=mid
    lo=np.vstack([lo,lo2]); hi=np.vstack([hi,hi2])
np.save(f'open_d{d}_s{s}.npy',np.stack([lo[keep],hi[keep]]))

# Case A of the f(1)-reduction: for all monic quartic h=x^4+b3x^3+b2x^2+b1x+s(k-q), h expanding, 1<=k<=K0*q,
# f=(x-1)h+s*k has HRP via some multiplier in ST.  Cell: (s, box over u1,u2,u3,kap) with u=b/q, kap=k/q.
import z3, json, sys, time, numpy as np, multiprocessing as mp, collections
from fractions import Fraction as Fr
from hurwitz import hurwitz_conditions, mobius_coeffs
G4=json.load(open('G_d4.json')); neg=lambda g:[c*(-1)**i for i,c in enumerate(g)]; G4=G4+[neg(g) for g in G4]
ST=[np.convolve(g,[1]*n).astype(np.int64).tolist() for g in G4 for n in range(1,10)]   # high->low
ST=[list(x) for x in dict.fromkeys(tuple(x) for x in ST)]
if int(__import__('os').environ.get('CASEB','0')):
    G5=json.load(open('G_d5.json')); ST=[list(x) for x in dict.fromkeys(tuple(x) for x in ST+G5+[neg(g) for g in G5])]
CASEB=int(__import__('os').environ.get('CASEB','0'))
FH=int(__import__('os').environ.get('FH','1'))
Q0=int(__import__("os").environ.get("Q0","40"))
def fcoef_np(B,s,k,q):   # B: (N,3) b1,b2,b3 ; returns f low->high (N,6)
    N=len(B); h=np.column_stack([s*(k-q),B[:,0],B[:,1],B[:,2],np.ones(N,np.int64)])
    f=np.zeros((N,6),np.int64); f[:,1:]+=h; f[:,:5]-=h; f[:,0]+=s*k; return f
def covers(G,F,q):
    gl=np.array(G[::-1]); L=len(gl); H=np.zeros((len(F),6+L-1),np.int64)
    for j in range(L): H[:,j:j+6]+=gl[j]*F
    return np.all(np.abs(H[:,1:-1])<=(q-1)[:,None],1)
def select(s,box,n=4000):
    rng=np.random.default_rng(abs(hash(str((s,box))))%2**32)
    lo=np.array([float(Fr(l)) for l,h in box]); hi=np.array([float(Fr(h)) for l,h in box])
    q=rng.integers(Q0,max(800,4*Q0),n); U=lo+(hi-lo)*rng.random((n,4))
    k=np.maximum(1,np.rint(U[:,3]*q)).astype(np.int64); B=np.rint(U[:,:3]*q[:,None]).astype(np.int64)
    h=np.column_stack([s*(k-q),B,np.ones(n,np.int64)])
    M=np.zeros((n,4,4)); M[:,0,:]=-(h[:,:-1][:,::-1])
    for i in range(1,4): M[:,i,i-1]=1
    ok=np.all(np.abs(np.linalg.eigvals(M))>1+1e-9,1)
    if CASEB: ok=~ok
    F=fcoef_np(B,s,k,q)
    M5=np.zeros((n,5,5)); M5[:,0,:]=-(F[:,:-1][:,::-1])
    for i in range(1,5): M5[:,i,i-1]=1
    ok&=np.all(np.abs(np.linalg.eigvals(M5))>1+1e-9,1)
    if not ok.any(): return []
    F=F[ok]; qq=q[ok]
    cov=np.array([covers(G,F,qq) for G in ST]); unc=np.ones(len(F),bool); ch=[]
    while unc.any():
        j=int(np.argmax((cov&unc).sum(1)))
        if not (cov[j]&unc).any(): break
        ch.append(ST[j]); unc&=~cov[j]
    return ch
def solve(cell,tmo=20):
    s,box=cell
    b=[z3.Real(f'b{i}') for i in (1,2,3)]; q=z3.Real('q'); k=z3.Real('k')
    S=z3.SolverFor('QF_NRA'); S.set('timeout',tmo*1000)
    S.add(q>=Q0,k>=1)
    for v,(l,h) in zip(b+[k],box):
        l=Fr(l);h=Fr(h); S.add(l.denominator*v>=l.numerator*q, h.denominator*v<=h.numerator*q)
    hc=[s*(k-q)]+b+[z3.RealVal(1)]
    sg=-s
    P=[z3.simplify(sg*x) for x in mobius_coeffs(hc,4,None,None,None)]
    if CASEB:
        S.add(z3.Or(*([x<=0 for x in P]+[z3.simplify(c)<=0 for c in hurwitz_conditions(P)])))
    else:
        for x in P: S.add(x>0)
        for c in hurwitz_conditions(P): S.add(z3.simplify(c)>0)
    f=[hc[0]*(-1)+s*k]+[hc[i-1]-hc[i] for i in range(1,5)]+[hc[4]]
    def addG(G):
        gl=G[::-1]; L=len(gl); v=[]
        for m in range(1,5+L-1):
            e=sum(gl[j]*f[m-j] for j in range(L) if 0<=m-j<=5); v.append(z3.Or(e>=q,e<=-q))
        S.add(z3.Or(*v))
    Pf=[z3.simplify(s*x) for x in mobius_coeffs(f,5,None,None,None)]
    for x in Pf: S.add(x>0)
    if FH:
        for c in hurwitz_conditions(Pf): S.add(z3.simplify(c)>0)
    used=select(s,box)
    for G in used: addG(G)
    for it in range(25):
        r=S.check()
        if r!=z3.sat: return str(r),len(used)
        M=S.model()
        def val(x):
            e=M.eval(x,model_completion=True)
            return float(e.as_fraction()) if z3.is_rational_value(e) else float(e.approx(15).as_fraction())
        Q=val(q); F=np.array([[val(x) for x in f]]); best=None
        for G in ST:
            gl=np.array(G[::-1],float); H=np.convolve(gl,F[0]); m=np.max(np.abs(H[1:-1]))/Q
            if best is None or m<best[0]: best=(m,G)
        if best[0]>=1 or best[1] in used: return 'sat_hard',[Q,F[0].tolist()]
        used.append(best[1]); addG(best[1])
    return 'iter',len(used)
def split(cell):
    s,box=cell; W=[4,6,4,1]
    w=[(Fr(h)-Fr(l))/W[i] for i,(l,h) in enumerate(box)]; i=max(range(4),key=lambda j:w[j])
    l,h=Fr(box[i][0]),Fr(box[i][1]); m=(l+h)/2
    b1=list(box);b2=list(box); b1[i]=(str(l),str(m)); b2[i]=(str(m),str(h)); return [(s,b1),(s,b2)]
def worker(c,qo):
    try: qo.put(solve(c))
    except Exception as e: qo.put(('ERR '+str(e)[:80],0))
if __name__=='__main__':
    STF=sys.argv[1]; T=float(sys.argv[2]); BUD=float(sys.argv[3]); NP=int(sys.argv[4]) if len(sys.argv)>4 else 4
    try: st=json.load(open(STF))
    except Exception:
        K0='1/4'; st={'todo':[(s,[('-4','4'),('-6','6'),('-4','4'),('0',K0)]) for s in (1,-1)],'done':[],'bad':[]}
    todo=[tuple(c) for c in st['todo']]; t0=time.time(); cnt=collections.Counter(); run=[]; nt=[]
    while (todo or run) and (time.time()-t0<BUD or run):
        while todo and len(run)<NP and time.time()-t0<BUD:
            c=todo.pop(0); qo=mp.Queue(); p=mp.Process(target=worker,args=(c,qo)); p.start(); run.append((p,qo,c,time.time()))
        time.sleep(0.05); nr=[]
        for p,qo,c,ts in run:
            if not qo.empty():
                r,x=qo.get(); p.join(); cnt[r.split()[0]]+=1
                if r=='unsat': st['done'].append(c)
                elif r=='sat_hard': st['bad'].append([c,x]); todo+=split(c)
                else: todo+=split(c)
            elif time.time()-ts>T: p.kill(); cnt['timeout']+=1; todo+=split(c)
            else: nr.append((p,qo,c,ts))
        run=nr
    st['todo']=nt+todo; json.dump(st,open(STF,'w'))
    vol=lambda c: float(np.prod([float(Fr(h)-Fr(l)) for l,h in c[1]]))
    tv=sum(vol(c) for c in st['todo']); dv=sum(vol(c) for c in st['done'])
    print(dict(cnt),'done',len(st['done']),'todo',len(st['todo']),'bad',len(st['bad']),'todo vol frac %.4f'%(tv/(tv+dv)),round(time.time()-t0))

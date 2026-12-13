# adaptive cell splitting: cell = rational box for t_i=a_i/q (i=1..d-1), sign s. Each cell solved by z3 with timeout; unknown -> split.
import z3, json, sys, time
from hurwitz import hurwitz_conditions, mobius_coeffs
from fractions import Fraction as Fr
from multiprocessing import Pool
from math import comb
d=int(sys.argv[1]); G=json.load(open(sys.argv[2])); Q0=int(sys.argv[3]); tmo=int(sys.argv[4]); budget=float(sys.argv[5]); statefile=sys.argv[6]
neg=lambda g:[c*(-1)**i for i,c in enumerate(g)]
GG=[g for g in G]+[neg(g) for g in G]
def solve(cell):
    s,box=cell
    a=[z3.Int(f'a{i}') for i in range(1,d)]; q=z3.Int('q')
    S=z3.SolverFor('QF_NIA'); S.set('timeout',tmo*1000)
    S.add(q>=Q0)
    for i,(lo,hi) in enumerate(box):
        lo=Fr(lo); hi=Fr(hi)
        S.add(lo.denominator*a[i]>=lo.numerator*q, hi.denominator*a[i]<=hi.numerator*q)
    coef=[s*q]+a+[z3.IntVal(1)]
    S.add(s*sum(coef)>0, s*sum(c*(-1)**i for i,c in enumerate(coef))>0)
    for r in [Fr(-1)+Fr(1,2**k) for k in range(1,8)]+[Fr(1)-Fr(1,2**k) for k in range(1,8)]+[Fr(0)]:
        D=r.denominator; S.add(s*sum(coef[i]*(r.numerator**i)*(D**(d-i)) for i in range(d+1))>0)
    P=[z3.simplify(s*x) for x in mobius_coeffs(coef,d,None,None,None)]
    for x in P: S.add(z3.simplify(x)>0)
    for cnd in hurwitz_conditions(P): S.add(z3.simplify(cnd)>0)
    for g in GG:
        gl=g[::-1]; L=len(gl); viol=[]
        for m in range(1,d+L-1):
            h=sum(gl[j]*coef[m-j] for j in range(L) if 0<=m-j<=d)
            viol.append(z3.Or(h>=q, h<=-q))
        S.add(z3.Or(*viol))
    r=S.check(); out={'cell':cell,'result':str(r)}
    if r==z3.sat:
        M=S.model(); out['f']=[1]+[M[a[i]].as_long() for i in range(d-2,-1,-1)]+[s*M[q].as_long()]
    return out
def split(cell):
    s,box=cell
    w=[Fr(hi)-Fr(lo) for lo,hi in box]; k=max(range(len(box)),key=lambda i:w[i]/comb(d,i+1))
    lo,hi=Fr(box[k][0]),Fr(box[k][1]); m=(lo+hi)/2
    b1=list(box); b2=list(box); b1[k]=(str(lo),str(m)); b2[k]=(str(m),str(hi))
    return [(s,b1),(s,b2)]
if __name__=='__main__':
    import os
    if os.path.exists(statefile): st=json.load(open(statefile)); todo=[tuple(c) for c in st['todo']]; done=st['done']; sats=st['sat']
    else:
        box=[(str(-comb(d,i)),str(comb(d,i))) for i in range(1,d)]; box[d-2]=('0',str(d))
        todo=[(s,box) for s in (1,-1)]; done=0; sats=[]
    t0=time.time(); cells=[]
    with Pool(4) as P:
        while todo and time.time()-t0<budget:
            batch=todo[:16]; todo=todo[16:]
            for o in P.imap_unordered(solve,batch):
                if o['result']=='unsat': done+=1; cells.append(o['cell'])
                elif o['result']=='sat': sats.append(o); print('SAT',o,flush=True)
                else: todo+=split(o['cell'])
            print(f'done {done}, todo {len(todo)}, sat {len(sats)}, t {time.time()-t0:.0f}',flush=True)
            json.dump({'todo':todo,'done':done,'sat':sats,'cells':cells},open(statefile,'w'))
    json.dump({'todo':todo,'done':done,'sat':sats,'cells':cells},open(statefile,'w'))

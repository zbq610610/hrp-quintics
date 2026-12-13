import z3, sys, time, os, json, sympy as sp
from hurwitz import hurwitz_conditions, mobius_coeffs
Q=json.loads(os.environ['Q']); g=json.loads(os.environ['G']); T=int(sys.argv[1])
q=z3.Real('q'); e=z3.Reals('e4 e3 e2 e1'); RHO=z3.RealVal(os.environ.get('RHO','1/50'))
# f high->low = (x+q)Q + E
fh=[z3.RealVal(1)]+[ (Q[i]+q*Q[i-1] if i<5 else q*Q[4]) for i in range(1,6)]
fh=[z3.RealVal(1)]+[q*Q[i-1]+(Q[i] if i<5 else 0) for i in range(1,6)]
for i in range(4): fh[i+1]=fh[i+1]+e[i]
import numpy as np
qq=1000; f0=[1]+[qq*Q[i-1]+(Q[i] if i<5 else 0) for i in range(1,6)]
P0=mobius_coeffs(f0[::-1],5,None,None,None); sg=1 if P0[-1]>0 else -1
Pm=[z3.simplify(sg*c) for c in mobius_coeffs(fh[::-1],5,None,None,None)]
S=z3.SolverFor('QF_NRA'); S.set('timeout',T*1000)
S.add(q>=1000)
for v in e: S.add(v<=RHO*q, v>=-RHO*q)
for c in Pm: S.add(c>0)
for c in hurwitz_conditions(Pm): S.add(z3.simplify(c)>0)
# covering conditions of g as integer-strengthened linear forms
xs,qs=sp.symbols('x q'); es=sp.symbols('e4 e3 e2 e1')
fs=sp.expand((xs+qs)*sum(c*xs**(4-i) for i,c in enumerate(Q))+es[0]*xs**4+es[1]*xs**3+es[2]*xs**2+es[3]*xs)
gs=sum(c*xs**(len(g)-1-i) for i,c in enumerate(g))
conds=[]
for c in sp.Poly(sp.expand(gs*fs),xs).all_coeffs()[1:-1]:
    c=sp.expand(c); sq=int(c.coeff(qs)); rest=sp.expand(c-sq*qs)
    lin=sum(int(rest.coeff(es[i]))*e[i] for i in range(4))+int(rest.subs({v:0 for v in es}))
    linstr=str(sp.expand(rest))
    if sq==0: conds.append(('free',linstr, z3.Or(lin>=q,lin<=-q)))
    elif abs(sq)==1: conds.append(('tight',str(sp.expand(-sq*rest))+'>=1', -sq*lin<=0))
    else: conds.append(('big',linstr, z3.Or(sq*q+lin>=q, sq*q+lin<=-q)))
if os.environ.get('LIST'):
    for i,c in enumerate(conds): print(i,c[0],c[1])
    sys.exit()
k=int(os.environ['K'])
if k>=0: S.add(conds[k][2])
else: conds=[('none','expanding-only',None)]+conds
if os.environ.get('HINT'): S.add(eval(os.environ['HINT'],{'z3':z3,'e4':e[0],'e3':e[1],'e2':e[2],'e1':e[3],'q':q}))
if os.environ.get('AX'): S.add(eval(os.environ['AX'],{'z3':z3,'e4':e[0],'e3':e[1],'e2':e[2],'e1':e[3],'q':q}))
t=time.time(); r=S.check(); print(os.environ.get('NAME'),k,conds[k][1],r,round(time.time()-t,1))
if r==z3.sat: print('   ',S.model())

import z3, sys, time
from hurwitz import hurwitz_conditions, mobius_coeffs
Q0=int(sys.argv[1]); RHO=z3.RealVal(sys.argv[2]); which=sys.argv[3]; tmo=int(sys.argv[4])
q,m,e3,A,B=z3.Reals('q m e3 A B')
fl=[q,1+e3+B,2*q-(m+A),2+e3,q-m,z3.RealVal(1)]     # low->high
# sign: evaluate at P* numerically
import numpy as np
P0=mobius_coeffs([1000,1,2000,2,1000,1],5,None,None,None); sg=1 if P0[-1]>0 else -1
P=[z3.simplify(sg*c) for c in mobius_coeffs(fl,5,None,None,None)]
S=z3.SolverFor('QF_NRA'); S.set('timeout',tmo*1000)
S.add(q>=Q0, m>=2)
import os
if os.environ.get('AX'): S.add(eval(os.environ['AX']))
for v in (m,e3,A,B): S.add(v<=RHO*q, v>=-RHO*q)
for c in P: S.add(c>0)
for c in hurwitz_conditions(P): S.add(z3.simplify(c)>0)
S.add(z3.Or(A==0,A<=-1))          # integer A<=0
S.add(z3.Or(B>=1,B<=-1,B==0))
if which=='B0':  S.add(B==0)
if which=='sgP': S.add(B>=1,e3<=0)
if which=='sgM': S.add(B<=-1,e3>=0)
if which=='E0': S.add(B==0, e3<=2*(-A), e3>=-2*(-A))
if which=='sign': S.add(z3.Or(z3.And(B>=1,e3<=0),z3.And(B<=-1,e3>=0)))
if which.startswith('m'):
    k=int(which[1:]); S.add(m==k) if k>-2 else S.add(m<=-2)
if which=='Em':  S.add(B<=-1,e3<=0, -e3<=-2*A-B)      # |e3| <= 2|A|+|B|  (negation of >=2a+b+1, integers)
if which=='Ep':  S.add(B>=1,e3>=0, e3<=-2*A+B)
t=time.time(); r=S.check(); print(which,Q0,sys.argv[2],r,round(time.time()-t,1))
if r==z3.sat: print(S.model())

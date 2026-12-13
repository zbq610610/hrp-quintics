import sympy as sp, json, itertools
x,q,m,e3,u2,e1=sp.symbols('x q m e3 u2 e1')
Phi=sp.Poly(x**2+1,x)
E=-m*x**4+e3*x**3-u2*x**2+e1*x
f=sp.expand((x+q)*(x**2+1)**2+E)
G=json.load(open('G_d5e.json')); neg=lambda g:[c*(-1)**i for i,c in enumerate(g)]
GG=[g for g in G+[neg(g) for g in G] if abs(g[-1])==1]
out=[]
for g in GG:
    gp=sp.Poly(g,x); B=(gp*Phi**2).all_coeffs()
    if max(abs(c) for c in B)>1: continue
    gf=sp.Poly(sp.expand(gp.as_expr()*f),x).all_coeffs()   # high->low
    conds=[]
    for c in gf[1:-1]:
        c=sp.expand(c); lead=sp.Poly(c,q).coeff_monomial(q) if c.has(q) else 0
        rest=sp.expand(c-lead*q)
        if lead==1: conds.append(sp.Le(rest,-1))
        elif lead==-1: conds.append(sp.Ge(rest,1))
        elif lead==0: pass
        else: conds=None;break
    if conds is None: continue
    out.append((g,conds))
for g,c in out: print(g,c)

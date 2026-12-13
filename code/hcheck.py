import sympy as sp, numpy as np
x,q,u,v,X,Y,t=sp.symbols('x q u v X Y t',real=True)
d1=u; d2=v-u; d3=-X-v+u; d4=Y+X+v
f=(x+q)*(x**2-x+1)**2 + d1*x**4+d2*x**3+d3*x**2+d4*x
e=sp.exp(sp.I*t); c=sp.cos(t); S=X+Y
h=(2*c-1)**2*(q+e)+(2*c-1)*(v+u*e)+S*sp.exp(-sp.I*t)-X
print('identity:',sp.simplify(sp.expand(f.subs(x,e)-e**2*h,complex=True).rewrite(sp.cos))==0)
print('Im h - s*(eps^2+u eps - S):',sp.simplify(sp.expand(sp.im(sp.expand(h,complex=True)) - sp.sin(t)*((2*c-1)**2+u*(2*c-1)-S))))
eps=sp.symbols('eps'); ReH=eps**2*(q+(1+eps)/2)+eps*(v+u*(1+eps)/2)+S*(1+eps)/2-X
print('Re h with eps^2=S-u eps:',sp.simplify(sp.rem(sp.expand(ReH),eps**2+u*eps-S,eps)-(q*S+Y+eps*(v-q*u+S))))
# numeric: expanding samples in C and E2 regions satisfy derived bounds
rng=np.random.default_rng(0); n=bad=0
for _ in range(400000):
    Q=int(np.exp(rng.uniform(np.log(1e3),np.log(1e8)))); m=lambda: int(np.exp(rng.uniform(0,np.log(Q/60))))
    uu=-int(rng.choice([0,m()])); vv=int(rng.choice([-1,1]))*m(); XX=int(rng.choice([-1,1]))*m(); YY=int(rng.choice([0,m()]))
    D=[uu,vv-uu,-XX-vv+uu,YY+XX+vv]
    if max(map(abs,D))>Q/50: continue
    F=np.convolve([1,Q],[1,-2,3,-2,1]).astype(float); F[1:5]+=D
    if not np.all(np.abs(np.roots(F))>1+1e-12): continue
    n+=1; SS=XX+YY
    if XX>=1 and not (vv>=0 and SS+vv>=0): bad+=1; print('C viol',Q,uu,vv,XX,YY)
    if XX<=-1 and YY>=1 and D[3]>=0 and not (vv>=YY-XX+1 and vv>=1-2*XX): bad+=1; print('E2 viol',Q,uu,vv,XX,YY)
    if SS>0 and uu<=0:
        em=-2*SS/(abs(uu)+np.sqrt(uu*uu+4*SS))
        if not (Q*SS+YY+em*(vv-Q*uu+SS)<0): bad+=1; print('crossing viol',Q,uu,vv,XX,YY)
print('expanding samples',n,'violations',bad)

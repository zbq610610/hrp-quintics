import sympy as sp
def hurwitz_conditions(coeffs_low_to_high):
    """coeffs of P(v) low->high (sympy/z3-compatible expressions). Return list of expressions that must all be >0
    for P to be Hurwitz stable, assuming leading coefficient >0 (we also return leading>0)."""
    a=coeffs_low_to_high; n=len(a)-1
    A=lambda i: a[n-i] if 0<=i<=n else 0   # A(0)=leading
    conds=[A(0)]
    # Hurwitz matrix H[i][j] = A(2(j+1)-(i+1)) ; determinants of leading principal minors
    import itertools
    def det(M):
        m=len(M)
        if m==1: return M[0][0]
        if m==2: return M[0][0]*M[1][1]-M[0][1]*M[1][0]
        return sum(((-1)**j)*M[0][j]*det([row[:j]+row[j+1:] for row in M[1:]]) for j in range(m) if not (isinstance(M[0][j],int) and M[0][j]==0))
    for k in range(1,n+1):
        M=[[A(2*(j+1)-(i+1)) for j in range(k)] for i in range(k)]
        conds.append(det(M))
    return conds
def mobius_coeffs(c, d, mul, add, one):
    """c: coeffs of p(x) low->high (length d+1). returns coeffs low->high of P(v)=(1-v)^d p((1+v)/(1-v)) evaluated at -v (so roots |x|>1 -> Hurwitz)."""
    from math import comb
    # (1+v)^i (1-v)^(d-i) ; then substitute v -> -v
    res=[0]*(d+1)
    for i in range(d+1):
        # poly (1+v)^i (1-v)^(d-i)
        pv=[0]*(d+1)
        for j in range(i+1):
            for k in range(d-i+1):
                pv[j+k]+=comb(i,j)*comb(d-i,k)*(-1)**k
        for m in range(d+1):
            if pv[m]: res[m]=res[m]+pv[m]*((-1)**m)*c[i]
    return res
if __name__=='__main__':
    import numpy as np
    rng=np.random.default_rng(0); bad=0
    for d in (3,4,5):
        for _ in range(3000):
            c=[float(rng.choice([1,-1])*rng.integers(2,8))]+list(rng.integers(-15,16,d-1).astype(float))+[1.0]
            P=mobius_coeffs(c,d,None,None,None)
            if P[-1]<0: P=[-x for x in P]
            conds=hurwitz_conditions(P)
            hz=all(x>0 for x in conds)
            ex=np.all(np.abs(np.roots(c[::-1]))>1)
            bad+= hz!=ex
    print('mismatches',bad)

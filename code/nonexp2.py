import numpy as np
TH=np.exp(1j*np.linspace(0,2*np.pi,257)[:-1])
def nonexp2(L,H):
    """L,H: (N,6) low->high coefficient intervals of p = s + t1 x + .. + t4 x^4 + eps x^5. True if every p in box has a root in the open unit disk."""
    C=(L+H)/2; W=(H-L)/2; N=len(C); out=np.zeros(N,bool)
    for n in range(N):
        c=C[n]; w=W[n]
        cc=c[::-1]
        while abs(cc[0])<1e-14: cc=cc[1:]
        r=np.roots(cc)
        for zi,z in enumerate(r):
            if abs(z)>=0.999: continue
            others=[abs(z-y) for yi,y in enumerate(r) if yi!=zi]
            rho=min(1-abs(z), (min(others)/2 if others else 1))*0.9
            if rho<=1e-6: continue
            X=z+rho*TH
            pv=np.abs(np.polyval(c[::-1],X))
            pert=sum(w[i]*np.abs(X)**i for i in range(6))
            # Lipschitz slack: |p'| <= sum i |c_i| R^(i-1), R=|z|+rho ; arc step = rho*2pi/256
            R=abs(z)+rho; der=sum(i*(abs(c[i])+w[i])*R**(i-1) for i in range(1,6)); step=rho*2*np.pi/256
            if np.min(pv-pert)-der*step/2>0: out[n]=True; break
    return out

import numpy as np, itertools, sys
p0=float(sys.argv[1]); DEG=int(sys.argv[2]); R=int(sys.argv[3]); W=0.03
cs=np.linspace(p0-W,p0+W,25)
C0s=np.array([[-1,1+2*c,-(1+2*c),1.0] for c in cs])   # low->high
B=1/(2*(1-cs))
for d in range(1,DEG+1):
    G=np.array(list(itertools.product(range(-R,R+1),repeat=d)),float)  # g0..g_{d-1}, monic
    G=G[G[:,0]!=0]
    G=np.hstack([G,np.ones((len(G),1))])            # low->high
    ok=np.ones(len(G),bool); D2s=[];D1s=[]
    for k,c0 in enumerate(C0s):
        D=np.zeros((len(G),d+4))
        for j in range(4): D[:,j:j+d+1]+=G*c0[j]
        ok&=np.all(np.abs(D[:,1:d+3])<1-1e-9,axis=1)  # middle coeffs index 1..d+1? (high: d+3 lead)
        D2s.append(D[:,d+2]); D1s.append(D[:,d+1])
    D2=np.array(D2s); D1=np.array(D1s)
    # D indexes low->high; tight coefficient pairs: generic coefficient conditions as in k2tab (approx)
    for s in (1,-1):
      for ps in (1,-1):
        good=ok & np.all(s*ps*D2>=-1e-12,axis=0) & (np.all(D1<B[:,None],axis=0) if s==-1 else np.all(D1>-B[:,None],axis=0))
        if good.any(): print(d,s,ps,good.sum(),G[good][:2].astype(int).tolist(),flush=True)
    print('deg',d,'done',flush=True)

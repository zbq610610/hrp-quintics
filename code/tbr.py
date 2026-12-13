import numpy as np, json, collections
G5=json.load(open('G_d5f.json')); G4=json.load(open('G_d4.json')); neg=lambda g:[c*(-1)**i for i,c in enumerate(g)]
ST=[np.convolve(g,[1]*n).astype(int).tolist() for g in G4+[neg(x) for x in G4] for n in range(1,10)]+G5+[neg(g) for g in G5]
ST=[list(x) for x in dict.fromkeys(tuple(x) for x in ST)]
GL=[(G,np.array(G[::-1],float)) for G in ST]
rng=np.random.default_rng(0); eta=0.05; eps=0.05
stats=collections.Counter(); unc=[]; who=collections.defaultdict(collections.Counter)
for it in range(20000):
    s=rng.choice([-1,1]); a=rng.uniform(0,eta); rho=1+rng.uniform(0,eta); th=rng.uniform(0.02,np.pi-0.02)
    C=np.real(np.poly([1+a,rho*np.exp(1j*th),rho*np.exp(-1j*th)]))[::-1]  # low->high, c0..c3
    if abs(C[0])>1+eta: continue
    P=rng.uniform(-eps,eps); w=10**rng.uniform(-8,-3)
    q=1/w; t=s*q/C[0]; quad=np.array([t,P*q,1.0])
    F=np.convolve(quad,C)  # low->high
    ok=None
    for G,g in GL:
        H=np.convolve(g,F)[1:-1]
        if np.all(np.abs(H)<q): ok=G; break
    stats[ok is not None]+=1
    if ok is None: unc.append((s,a,rho,th,P,w))
    else: who[(s,int(np.sign(P)),int(th/np.pi*6))][str(ok)]+=1
print(dict(stats))
for u in unc[:10]: print('UNC',np.round(u,4))
for k in sorted(who): print(k, who[k].most_common(2))

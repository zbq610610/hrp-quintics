import numpy as np, mpmath as mp
mp.mp.dps=40
rng=np.random.default_rng(3); rows=[]
# construct integer f near the degenerate direction: f ≈ (x^2 + p x + t) * (x-1)(x^2-2cx+1), round to integers, keep expanding
for it in range(60000):
    q=int(10**rng.uniform(3,6)); s=rng.choice([-1,1]); c=rng.uniform(-0.95,0.95)
    P=rng.uniform(-0.05,0.05)*rng.choice([1,0.1,0.01])
    C=np.array([-1,1+2*c,-(1+2*c),1.0])     # low->high, (x-1)(x^2-2cx+1)
    t=-s*q; F=np.convolve([t,P*q,1.0],C)
    F=np.rint(F+rng.integers(-3,4,6)*rng.choice([0,1])).astype(np.int64); F[0]=s*q; F[5]=1
    r=np.roots(F[::-1].astype(float))
    if np.min(np.abs(r))<=1+1e-12: continue
    rs=sorted(r,key=abs); sm=rs[:3]
    C0=abs(sm[0]*sm[1]*sm[2]); d=1-1/C0
    rows.append((float(q*d),q,s,round(c,3),F.tolist()))
rows.sort(); print('n',len(rows))
for x in rows[:15]: print(round(x[0],4),x[1:4])
import collections
B=collections.defaultdict(list)
for x in rows: B[round(np.floor(x[3]*10)/10,1)].append(x[0])
for k in sorted(B): print('c in [%.1f,%.1f): n %4d  min q*def %.3f   1+2c≈%.2f'%(k,k+0.1,len(B[k]),min(B[k]),1+2*(k+0.05)))

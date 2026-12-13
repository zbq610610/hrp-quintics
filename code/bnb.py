# Branch & bound covering certificate (pilot, float intervals)
import numpy as np, json, sys, itertools, time
from collections import deque
d=int(sys.argv[1]); G=json.load(open(sys.argv[2])); Q0=int(sys.argv[3]); s=int(sys.argv[4]); maxdepth=int(sys.argv[5])
neg=lambda g:[c*(-1)**(len(g)-1-i) for i,c in enumerate(g)]
GG=[g for g in G]+[neg(g) for g in G]
# interval helpers: represent interval as (lo,hi)
def iadd(a,b): return (a[0]+b[0],a[1]+b[1])
def isub(a,b): return (a[0]-b[1],a[1]-b[0])
def imul(a,b):
    p=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]); return (min(p),max(p))
def iabs(a):
    if a[0]>=0: return a
    if a[1]<=0: return (-a[1],-a[0])
    return (0,max(-a[0],a[1]))
def rouche_nonexp(box):
    # certify a root in the open unit disk for every poly in box via Rouche around a root of the center poly
    cen=[s]+[(box[i][0]+box[i][1])/2 for i in range(d-1)]+[(box['e'][0]+box['e'][1])/2]
    hw=[0.0]+[(box[i][1]-box[i][0])/2 for i in range(d-1)]+[(box['e'][1]-box['e'][0])/2]
    hi=[c for c in cen]
    while len(hi)>1 and abs(hi[-1])<1e-300: hi.pop()
    if len(hi)<2: return False
    R=np.roots(hi[::-1])
    for z0 in sorted(R,key=abs):
        if abs(z0)>=1: break
        others=[abs(z0-z) for z in R if z is not z0]
        r=0.5*min([1-abs(z0)]+[o for o in others if o>1e-12])
        if r<=1e-9: continue
        th=np.linspace(0,2*np.pi,129)[:-1]; Z=z0+r*np.exp(1j*th)
        vals=np.abs(np.polyval(np.array(cen[::-1]),Z))
        # Lipschitz slack between sample points: |p'| <= sum i|c_i|(|z0|+r)^(i-1), arc step r*2pi/128
        M=abs(z0)+r
        lip=sum(i*abs(cen[i])*M**(i-1) for i in range(1,len(cen)))*r*2*np.pi/128
        pmin=vals.min()-lip
        pert=sum(hw[i]*M**i for i in range(len(cen)))
        if pmin>pert: return True
    return False
def nonexpanding(coef):
    # coef: list of intervals c0..cn (low->high), formal degree n. returns True if certified NOT expanding on whole box
    p=coef
    while len(p)>1:
        c0=p[0]; cn=p[-1]
        A=iabs(c0); B=iabs(cn)
        if A[1]<=B[0]: return True          # |c0|<=|cn| everywhere -> fails
        n=len(p)-1
        rev=p[::-1]
        p=[isub(imul(c0,p[i]),imul(cn,rev[i])) for i in range(n)]   # degree n-1 (top cancels)
    return False
def covered(box):
    # box: dict intervals for t_1..t_{d-1}, eps ; poly scaled coeffs low->high: [s, t1..t_{d-1}, eps]
    coef=[(s,s)]+[box[i] for i in range(d-1)]+[box['e']]
    for g in GG:
        gl=g[::-1]   # low->high
        ok=True
        for m in range(1,d+len(gl)-1):
            # c_m = sum_j gl[j]*coef[m-j], linear in vars -> interval exact (each var appears once? coef index m-j distinct per j) yes
            lo=hi=0.0
            for j,gj in enumerate(gl):
                k=m-j
                if 0<=k<=d and gj:
                    a=coef[k]; lo+=min(gj*a[0],gj*a[1]); hi+=max(gj*a[0],gj*a[1])
            # need |c_m| + eps <= 1 ; eps variable appears possibly in c_m via k=d -> combine exactly:
            # handle by conservative: add eps upper bound
            e=box['e'][1]
            if hi+e>1+1e-12 or -lo+e>1+1e-12: ok=False; break
        if ok: return g
    return None
from math import comb
init={i:(-comb(d,i+1)*1.0,comb(d,i+1)*1.0) for i in range(d-1)}   # t_{i+1} = a_{i+1}/q, |a_k|<=C(d,k)q
init[d-2]=(0.0,init[d-2][1])   # mirror symmetry: t_{d-1}>=0
init['e']=(0.0,1.0/Q0)
stack=[(init,0)]; nboxes=0; cov=0; nonexp=0; stuck=[]; t0=time.time()
keys=list(range(d-1))+['e']
while stack:
    box,dep=stack.pop(); nboxes+=1
    coef=[(s,s)]+[box[i] for i in range(d-1)]+[box['e']]
    if nonexpanding(coef) or rouche_nonexp(box): nonexp+=1; continue
    if covered(box): cov+=1; continue
    if dep>=maxdepth: stuck.append(box); continue
    # split widest (relative) dimension
    w={k:(box[k][1]-box[k][0])/(1.0 if k!='e' else 1.0/Q0)*(1 if k!='e' else 0.5) for k in keys}
    k=max(w,key=w.get); m=(box[k][0]+box[k][1])/2
    b1=dict(box); b1[k]=(box[k][0],m); b2=dict(box); b2[k]=(m,box[k][1])
    stack+=[(b1,dep+1),(b2,dep+1)]
print(json.dumps(dict(d=d,Q0=Q0,s=s,boxes=nboxes,covered=cov,nonexpanding=nonexp,stuck=len(stuck),secs=round(time.time()-t0,1))))
json.dump(stuck,open(f'stuck_d{d}_s{s}.json','w'))

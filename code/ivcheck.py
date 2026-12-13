import json, sys
from mpmath import iv, mpf
iv.dps=30
import os
ETA=mpf(os.environ.get('ETA','0.02')); EPS=mpf(os.environ.get('EPS','0.02')); WMAX=mpf(1)/1000
def pmul(A,B):
    R=[iv.mpf(0)]*(len(A)+len(B)-1)
    for i,x in enumerate(A):
        for j,y in enumerate(B): R[i+j]=R[i+j]+x*y
    return R
def check_box(s,ps,g,box):
    a,r,c,P,w=box
    tau=-s/((1+a)*r*r)
    C=[-(1+a)*r*r, r*r+2*r*c*(1+a), -(2*r*c+1+a), iv.mpf(1)]
    D=pmul([iv.mpf(x) for x in g[::-1]],C); d=len(g)-1
    F=pmul([tau,P,w],C); H=pmul([iv.mpf(x) for x in g[::-1]],F)
    for m in range(1,len(H)-1):
        if m==d+3: continue
        if not (H[m].b<1 and H[m].a>-1): return ('coef',m)
    # tight coefficient m=d+3: Hm = tau + P*D[d+2] + w*D[d+1]
    Hm=H[d+3]
    if s==1:
        if not Hm.b<1: return ('top-up',)
        PD=P*D[d+2]
        if PD.a<0: return ('sign',)
        if D[d+1].a>=0: return 'ok'
        M=(1+a)*r*r*abs(tau+P+w)*(1-2*r*c+r*r)*(-D[d+1])
        return 'ok' if M.b<1 else ('K2',)
    else:
        if not Hm.a>-1: return ('top-dn',)
        PD=P*D[d+2]
        if PD.b>0: return ('sign',)
        if D[d+1].b<=0: return 'ok'
        M=(1+a)*r*r*abs(tau+P+w)*(1-2*r*c+r*r)*D[d+1]
        return 'ok' if M.b<1 else ('K2',)
def split(box,k):
    b=list(box); lo,hi=b[k].a,b[k].b; m=(lo+hi)/2
    b1=list(b); b2=list(b); b1[k]=iv.mpf([lo,m]); b2[k]=iv.mpf([m,hi]); return b1,b2
def prove(s,ps,g,clo,chi,maxdepth=14):
    P=iv.mpf([-EPS,0]) if ps<0 else iv.mpf([0,EPS])
    st=[([iv.mpf([0,ETA]),iv.mpf([1,1+ETA]),iv.mpf([clo,chi]),P,iv.mpf([0,WMAX])],0)]; n=0; fails=[]
    while st:
        box,dep=st.pop(); n+=1
        r=check_box(s,ps,g,box)
        if r=='ok': continue
        if dep>=maxdepth: fails.append((r,[ (float(x.a),float(x.b)) for x in box])); 
        else:
            # split widest relative: cycle c, a, r, P, w
            k=[2,0,1,3,4][dep%5]; b1,b2=split(box,k); st+= [(b1,dep+1),(b2,dep+1)]
        if len(fails)>3: break
    return n,fails
if __name__=='__main__':
    secs=json.loads(open(sys.argv[1]).read())
    out=[]
    for sec in secs:
        s,lo,hi,ps,g=sec[:5]
        n,f=prove(s,ps,g,lo,hi,int(sys.argv[2]) if len(sys.argv)>2 else 10)
        print(s,lo,hi,ps,g,'boxes',n,'OK' if not f else ('FAIL',f[0]),flush=True)

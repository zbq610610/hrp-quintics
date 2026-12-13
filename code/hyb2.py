# full hybrid driver over non-slice cells. state: list of pending boxes (s, lo[5], hi[5]) as floats, eps in last coord.
import json,sys,numpy as np,os,time,multiprocessing as mp,collections
sys.path.insert(0,'/root/work')
import hyb, cellbnb3 as C
from nonexp2 import nonexp2
from fractions import Fraction as Fr
d=5
def numeric(s,lo,hi,LEV=8):
    lo=np.array([lo]); hi=np.array([hi])
    for lev in range(LEV+1):
        N=len(lo); L=np.hstack([np.full((N,1),float(s)),lo]); H=np.hstack([np.full((N,1),float(s)),hi])
        cov=C.covered(L,H); ne=np.zeros(N,bool); idx=np.where(~cov)[0]
        if len(idx): ne[idx[C.nonexp(L[idx],H[idx])]]=True
        idx=np.where(~cov&~ne)[0]
        if len(idx): ne[idx[nonexp2(L[idx],H[idx])]]=True
        keep=~cov&~ne; lo,hi=lo[keep],hi[keep]
        if len(lo)==0 or lev==LEV: break
        w=hi-lo; k=np.argmax(w[:,:d-1]/np.array([5,10,10,5]),1); r=np.arange(len(lo)); mid=(lo[r,k]+hi[r,k])/2
        lo2=lo.copy(); hi2=hi.copy(); hi[r,k]=mid; lo2[r,k]=mid; lo=np.vstack([lo,lo2]); hi=np.vstack([hi,hi2])
    return lo,hi
def deleg(s,lo,hi):
    # upper bound of s*f(1)/q and s*f(-1)/q over the box (t1..t4, eps)
    up1=1+sum(max(s*lo[i],s*hi[i]) for i in range(5))
    upm=1+sum(max(s*(-1)**(i+1)*lo[i],s*(-1)**(i+1)*hi[i]) for i in range(5))
    return up1<=0.25 or upm<=0.25
def task(b):
    s,lo,hi,depth=b; lo=np.array(lo); hi=np.array(hi)
    if deleg(s,lo,hi): return 'deleg',[b]
    r=hyb.z3box((s,lo,hi,6000))
    if r=='sat': r=hyb.z3box((s,lo,hi,8000,12))
    if r=='unsat': return 'unsat',[]
    if depth>=6 or (depth>=1 and abs((lo[3]+hi[3])/2)>0.9): return 'fail',[b]
    L,H=numeric(s,lo,hi,LEV=4)
    return r,[(s,l.tolist(),h.tolist(),depth+1) for l,h in zip(L,H)]
if __name__=='__main__':
    STF=sys.argv[1]; BUD=float(sys.argv[2])
    if os.path.exists(STF): st=json.load(open(STF))
    else:
        T=[c for c in json.load(open('st9_d5.json'))['todo'] if not (len(c)>2 and c[2])]
        boxes=[]
        for c in T:
            s,box=c[0],c[1]
            lo=[float(Fr(l)) for l,h in box]+[0.0]; hi=[float(Fr(h)) for l,h in box]+[C.E]
            L,H=numeric(s,lo,hi,LEV=8); boxes+=[(s,l.tolist(),h.tolist(),0) for l,h in zip(L,H)]
        st={'pending':boxes,'fail':[],'closed':0,'ncells':len(T)}; print('initial boxes',len(boxes),flush=True)
    t0=time.time(); cnt=collections.Counter()
    with mp.Pool(4) as p:
        while st['pending'] and time.time()-t0<BUD:
            batch=st['pending'][:200]; st['pending']=st['pending'][200:]
            for r,new in p.imap_unordered(task,batch):
                cnt[r]+=1
                if r=='unsat': st['closed']+=1
                elif r=='fail': st['fail']+=new
                elif r=='deleg': st.setdefault('deleg',[]).extend(new)
                else: st['pending']=new+st['pending']
            json.dump(st,open(STF+'.tmp','w')); os.replace(STF+'.tmp',STF)
    print(dict(cnt),'closed',st['closed'],'pending',len(st['pending']),'fail',len(st['fail']),round(time.time()-t0),flush=True)

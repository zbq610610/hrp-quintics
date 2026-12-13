exec(open("tbrz.py").read().split("if __name__")[0])
import sys
K2="(tau+P+w)*(tau+P+w)*a*a*(1-2*rho*c+rho*rho)*(1-2*rho*c+rho*rho)>=w*w"
def one(job):
    s,clo,chi,pside,g,m,side,T=job
    a,rho,c,P,w,tau=z3.Reals('a rho c P w tau')
    S=z3.SolverFor('QF_NRA'); S.set('timeout',T*1000)
    S.add(a>0,a<=ETA,rho>1,rho<=1+ETA,c>=clo,c<=chi,P>=-EPS,P<=EPS,w>0,w<=z3.RealVal(1)/Q0, tau*(1+a)*rho*rho==-s)
    S.add(P<=0 if pside<0 else P>=0); S.add(eval(K2))
    lo_t=z3.RealVal(1)/((1+z3.RealVal(ETA))**3)
    S.add(s*tau<0, tau*tau<1, tau*tau>=lo_t*lo_t)
    C=[-(1+a)*rho*rho, rho*rho+2*rho*c*(1+a), -(2*rho*c+1+a), z3.RealVal(1)]
    H=poly_mul([z3.RealVal(x) for x in g[::-1]],poly_mul([tau,P,w],C))[m]
    S.add(H>=1 if side>0 else H<=-1)
    t=time.time(); r=S.check(); return (s,clo,chi,pside,str(g),m,side,str(r),round(time.time()-t,1))
if __name__=='__main__':
    secs=json.loads(sys.argv[1]); T=int(sys.argv[2]); jobs=[]
    for s,clo,chi,pside,g in secs:
        n=len(g)+5
        for m in range(1,n-1):
            for side in (1,-1): jobs.append((s,clo,chi,pside,g,m,side,T))
    R=[]
    with ProcessPoolExecutor(int(os.environ.get('NP','3'))) as ex:
        for r in ex.map(one,jobs,chunksize=4): R.append(r); print('R',r,flush=True)
    import collections
    bysec=collections.defaultdict(list)
    for r in R: bysec[r[:5]].append(r[7])
    for k,v in bysec.items(): print(k, 'ALL UNSAT' if all(x=='unsat' for x in v) else collections.Counter(v),flush=True)
    for r in R:
        if r[7]!='unsat': print('  ',r)

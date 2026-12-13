import json,re,sys,numpy as np, os
exec(open('k2tab.py').read().split("cs=np.linspace(-0.99")[0])
exec(open('ivcheck.py').read().split("if __name__")[0])
F=[]
for l in open(sys.argv[1]):
    if 'FAIL' in l:
        m=re.match(r"(-?1) (-?[\d.]+) (-?[\d.]+) (-?1) (\[.*?\]) boxes",l)
        F.append([int(m.group(1)),float(m.group(2)),float(m.group(3)),int(m.group(4)),json.loads(m.group(5))])
for s,lo,hi,ps,g0 in F:
    cands=[]
    for c in np.linspace(lo,hi,7):
        for G,_ in GL:
            if ok(G,c,s,ps) and G not in cands: cands.append(G)
    cands=sorted([G for G in cands if all(ok(G,c,s,ps) for c in np.linspace(lo,hi,9))],key=len)[:6]
    res='FAIL'
    for G in cands:
        n,f=prove(s,ps,G,lo,hi,12)
        if not f: res=('OK',G); break
    print(s,lo,hi,ps,'cands',len(cands),res,flush=True)

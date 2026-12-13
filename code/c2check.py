import json,sys,subprocess,os,re
d=int(sys.argv[1]); state=sys.argv[2]; G=sys.argv[3]; Q0=sys.argv[4]; tl=sys.argv[5]
src=open('smt5.py').read().split("if __name__")[0]
sys.argv=['x',str(d),G,Q0,'60','0','none']
exec(src.replace("r=S.check(); out={'cell':cell,'result':str(r)}","return S"))
cells=json.load(open(state))['cells']; os.makedirs(f'c2_smt_d{d}',exist_ok=True); res={}
for i,c in enumerate(cells):
    S=solve(c); fn=f'c2_smt_d{d}/cell{i}.smt2'
    txt='(set-logic QF_NRA)\n'+S.to_smt2().replace('() Int)','() Real)')
    open(fn,'w').write(txt)
    o=subprocess.run(['python3','runcvc5.py',fn,tl],capture_output=True,text=True).stdout.strip()
    r=o.split()[1] if o else 'ERR'; res[r]=res.get(r,0)+1; print(i,o,flush=True)
print('SUMMARY',res)

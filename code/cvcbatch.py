import subprocess,sys,glob,collections
from concurrent.futures import ThreadPoolExecutor
fs=sorted(glob.glob(sys.argv[1]+'/*.smt2')); tl=sys.argv[2]
def run(f):
    try: o=subprocess.run(['python3','runcvc5.py',f,tl],capture_output=True,text=True,timeout=int(tl)//1000+30).stdout.strip()
    except subprocess.TimeoutExpired: o=f+' timeout'
    return (o.split()[1] if len(o.split())>1 else 'ERR'),f
R=[]
with ThreadPoolExecutor(int(sys.argv[3])) as ex:
    for x in ex.map(run,fs): R.append(x); print(x[0],x[1],flush=True)
C=collections.Counter(r for r,f in R); print('SUMMARY',dict(C))
for r,f in R:
    if r!='unsat': print(r,f)

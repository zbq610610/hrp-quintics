# chain prover: lemmas in order; each proven over all X-blocks (beta then oneB) becomes a hint
import subprocess, os, sys, json
from concurrent.futures import ThreadPoolExecutor
reg=sys.argv[1]; lemmas=json.loads(sys.argv[2]); blocks=json.loads(sys.argv[3]); T=sys.argv[4]
hints=json.loads(os.environ.get('H0','[]'))
P1=os.environ.get('P1','a6beta.py'); P2=os.environ.get('P2','a6oneB.py')
def run(job):
    lem,bk=job; ax=f"z3.And({reg},{bk})"; h="z3.And(True,"+",".join(hints+['True'])+")"; E,c=lem.rsplit(">=",1); neg=f"(({E})<=({c})-1)"
    for prog in (P1,P2):
        try: o=subprocess.run(["python3",prog,T],env=dict(os.environ,AX=ax,NEG=neg,HINT=h),capture_output=True,text=True,timeout=int(T)+40).stdout
        except subprocess.TimeoutExpired: o='killed'
        res=o.split('|')[-1].split()[0] if '|' in o else 'x'
        if res=='unsat': return bk,'unsat'
        if res=='sat': return bk,'SAT '+o.strip()[-150:]
    return bk,'UNKNOWN'
for lem in lemmas:
    with ThreadPoolExecutor(int(os.environ.get('NP','4'))) as ex: R=list(ex.map(run,[(lem,b) for b in blocks]))
    bad=[r for r in R if r[1]!='unsat']
    print(lem,'PROVEN' if not bad else 'NOT', bad[:3],flush=True)
    if not bad: hints.append(lem)
print('HINTS',json.dumps(hints),flush=True)

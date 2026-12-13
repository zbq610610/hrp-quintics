import os
D=os.environ.get('Z3DUMP')
if D:
    try:
        import z3, uuid
        _orig=z3.Solver.check
        def check(self,*a):
            r=_orig(self,*a)
            if str(r)=='unsat':
                txt=self.to_smt2()
                if '(set-logic' not in txt: txt='(set-logic ALL)\n'+txt
                open(os.path.join(D,uuid.uuid4().hex+'.smt2'),'w').write(txt.replace('() Int)','() Real)'))
            return r
        z3.Solver.check=check
    except Exception as e: pass

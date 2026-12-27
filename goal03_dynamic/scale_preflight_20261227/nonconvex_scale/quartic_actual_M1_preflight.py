"""First passive insertion in actual first-error operator M.
Auxiliary Gaussian perturbation only, actual remainder not bounded."""
from quartic_second_skew_conditional import *
from quartic_mixed_stationary_audit import BC
from quartic_mixed_physical_response import Cpass
class MixedCB(Operator):
    def __init__(self):pass
    @lru_cache(maxsize=20000)
    def act(self,kind,w):
        if kind==0:return Cpass(w,len(w)+2)
        if kind==1:return BC(w,len(w)+1)
        return ()
    def all(self,seq,gaps):
        P=[{():np.ones(len(gaps))},{},{},{}]
        for j,k in enumerate(seq):
            P=self.mult(P,k);P=self.prop(P,np.array(gaps)[:,j])
        return P
def run15():
    t=time.time();D=tasks();O=MixedCB()
    # use representative small group before expensive full expansion.
    seqs=sorted(D,key=lambda k:len(D[k]));seq=next(s for s in seqs if len(s)==4 and len(D[s])>=3)
    gaps=list(D[seq]);P=O.all(seq,gaps)
    out=dict(scope='first auxiliary physical-passive C and translated active B mixed conditional insertion, not actual response',sequence=seq,n_patterns=len(gaps),word_counts=[len(p)for p in P],rank_counts=[dict(Counter(map(len,p)))for p in P],elapsed=time.time()-t)
    (here/'quartic_actual_M1_preflight.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run15()

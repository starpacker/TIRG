"""Operator norm bound by the largest total-momentum block."""
from pairing import *
def compute(api,c,s):
    B,Q,v,lo=refine.kernel(api,c,s)
    return [[[str(M.ur(max(Q[i,j].values()))) for j in range(i+1)] for i in range(7)],
        [[str(M.ur(max(B[i][j].values())))for j in range(i+1)]for i in range(7)]]
if __name__=='__main__':
    with refine.tool() as api:
        for c in sys.argv[1]:
            for s in (1,-1):
                v=compute(api,c,s)
                print(c,s,[[round(float(F(z)/F(r[0])),3)for z in r]for r in v[0]],flush=True)
                p=here/('op'+tag(c,s)+'.json')
                if p.is_file():assert json.loads(p.read_bytes())==v
                elif '--save'in sys.argv:
                    with p.open('x')as f:json.dump(v,f);f.write('\n')

"""Untie the marked derivative slot in the high-rank Wick estimate."""
from pathlib import Path
import sys
hereM=Path(__file__).resolve().parent
sys.path.insert(0,str(hereM.parent/'density_signed_check'))
from sharp import *
from math import sqrt
import numpy as np
def transform():
    rep={i:min(g[i]for g in G)for i in range(123)}
    tables={}
    for r in (2,3):
        vals=np.zeros((123,9,73),dtype=float)
        for k in sorted(set(rep.values())):
            freq=kernels(k,r)
            for n in range(4,9):
                for p in range(73):
                    rel=1487*n+4500*p-q[k]
                    if rel<=0:continue
                    vals[k,n,p]=comb(n+r-1,r)*sum(float(t)/(rel+x) for x,t in freq.items())
        tables[r]=vals[[rep[i]for i in range(123)]]
    return tables
def run(path):
    src=config('density_full_mark/gradient')
    assert digest(path)==src['sha256']
    tt=transform()
    rate=np.array(q)
    rows=np.memmap(path,dtype='u8,f8,8f8,f8',mode='r')
    table=np.zeros((4,9,4))
    for j in range(0,len(rows),16384):
        p=rows[j:j+16384]
        nn=p['f0']>>56
        for n0 in set(nn.tolist()):
            n=int(n0)
            if n<4:continue
            t=p[nn==n]
            H=((t['f0'][:,None]>>np.arange(7*(n-1),-1,-7,dtype='u8'))&127).astype(int)
            c=np.cumprod(rate[H]/500.,axis=1)[:,-1]
            lam=rate[H].sum(axis=1)
            shell=(lam-1487*n)//4500
            order=np.zeros(len(H))
            for g in G:
                z=np.frombuffer(g,'u1')
                order+=np.all(np.sort(z[H],axis=1)==H,axis=1)
            w=order/(48*c)
            for i in range(n):w*=1+(H[:,:i]==H[:,i,None]).sum(axis=1)
            f=t['f1'][:,None];v=t['f3'][:,None];y=t['f2'][:,:n]
            for i,b in enumerate((f+v-y,f-y,v,f+v)):
                a=w[:,None]*rate[H]*b*b/500
                table[i,n,0]+=a.sum()
                for r in (2,3):table[i,n,r]+=(a*tt[r][H,n,shell[:,None]]).sum()
    for j,k0 in enumerate((5,6,1,3)):
        assert np.allclose(table[j,4:,0],np.asarray(src['terms'])[4:,k0],atol=1e-9,rtol=1e-9)
    return dict(columns=['active+static','active','static','all_slots'],rows=table[:,4:,[0,2,3]].transpose(1,0,2).tolist(),
                norms=np.sqrt(table[:,4:,:][:,:,[0,2,3]]).tolist())
if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1])),indent=1))

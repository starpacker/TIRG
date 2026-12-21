"""A=3 weighted true-semigroup estimate for 2<=p<infinity.
No physical moment inputs beyond the existing Gaussian form and Wick vertices.
"""
from pathlib import Path
import sys
homep=Path(__file__).resolve().parent
sys.path.insert(0,str(homep.parent/'density_lag_three_end'))
from occ import *
from pweight import Move,reprice
def raw_rows(E,V,s):
    result={}
    for js in subsets(len(s)):
        read=tuple(s[j][0]for j in js)
        vals=np.zeros((len(V[()])+len(read),V[()].shape[1]))
        den=prod(iv[idx[g]]for g in read)
        for mask in product(range(2),repeat=len(read)):
            labels=tuple(122-idx[g]if r else idx[g]for g,r in zip(read,mask))
            for m in range(4,len(V[()])):
                mass=V[()][m]**2
                if not read:price=V[()][m]
                else:
                    cost=V[tuple(sorted(labels))][m]**2
                    if len(labels)==2:
                        x,y=labels
                        if x==y:
                            if not mask[0]:cost+=4*V[(x,)][m]**2+2*mass
                        else:cost+=(1-mask[0])*V[(y,)][m]**2+(1-mask[1])*V[(x,)][m]**2+(1-mask[0])*(1-mask[1])*mass
                    elif not mask[0]:cost+=mass
                    price=np.minimum(np.sqrt(cost*den),read_cost(E,read,mask,m)*V[()][m])
                vals[m+len(read)-2*sum(mask)]+=price
        result[tuple(js)]=vals**2
    return result
def inputs():
    old=read(site/'occ.json')['detailed']
    for E in selected():
        Z,W=combine(E)
        for j,t in enumerate(W):
            A={h:v[:,10*j:10*j+10]for h,v in Z.items()}
            i,s,k=key(t.replace('-','/'))
            raw=raw_rows(E,A,s)
            orig=adjusted(E,A,s)
            for slot,row in raw.items():
                np.testing.assert_allclose(np.sqrt(row.sum(axis=0)),orig[''.join(map(str,slot))],rtol=2.e-10,atol=3.e-12)
            yield t,np.array(old[t]),Move(i,s,k,A[()]**2,raw)
def show(rows):
    projected={t:row['new']for t,row in rows.items()}
    best={t:row['best']for t,row in rows.items()}
    m=aggregate(best,lambda _:True)
    V=np.array(m['matrix'])
    V[:,:3]+=np.asarray(read(stage/'response.json')['all']['matrix'])[:,:3]
    return dict(rows=rows,direct_move=aggregate(projected,lambda _:True),best=m,all=fees(V))
def trial():
    rows={}
    for t,old,account in inputs():
        y=reprice(account)
        rows[t]=dict(new=y.tolist(),best=np.minimum(y,old).tolist())
    r=show(rows)
    for k in ('direct_move','best','all'):print(k,r[k],flush=True)
    return r
if __name__=='__main__':
    r=trial()
    p=homep/'move.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(r,g,indent=1);g.write('\n')
    else:
        old=read(p)
        np.testing.assert_allclose(r['all']['matrix'],old['all']['matrix'],rtol=3.e-7)

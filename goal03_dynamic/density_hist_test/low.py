"""Reverse all generator branches at fixed output words in ranks zero to six."""
from reconstruct import *
from math import comb
from itertools import combinations_with_replacement
from functools import cache
@cache
def pool(j):
    if not j:return np.empty((1,0),np.int16)
    return np.array(list(combinations_with_replacement(range(123),j)),np.int16)
@cache
def fields(j):
    v=pool(j)
    return m[v].sum(axis=1),np.prod(np.array([int(500*t)for t in Q],np.int64)[v],axis=1)
@cache
def choose(a,b):
    return np.array([comb(a+i,i)for i in range(b+1)],np.int64)
def entry(h,X,grid,tab,st):
    # All output subsets, differentiated input slots, and contracted hidden words.
    o=len(orbit(h))
    n=len(h)
    total=np.array([F()]*4,dtype=object)
    scans=Counter()
    if h:
        k=pos(tab,np.array([list(h)],np.int16))[0]
        total-=sum(Q[j]for j in h)*X[k]/grid
    for r in range(min(3,n)+1):
        for P in sorted(set(combinations(h,r))):
            B=list(h)
            for t in P:B.remove(t)
            for s in range(min(3-r,5-len(B))+1):
                d=s+r
                charge,qj=fields(s)
                a=id4[85000+sum(m[t]for t in P)-charge]
                i=np.flatnonzero(a>=0)
                if len(i)==0:continue
                j=pool(s)[i]
                C=np.column_stack([np.tile(np.array(B,np.int16),(len(j),1)),j,a[i]])
                b=pos(tab,C)
                scans[len(B)+s+1]+=len(i)
                mult=(C==a[i,None]).sum(axis=1)
                for t,z in Counter(B).items():mult*=choose(z,s)[(j==t).sum(axis=1)]
                u=mult*st[b]
                if d==2:
                    pair=(P[0] if r else 122-j[:,0],P[1]if r==2 else 122-j[:,-1])
                    z=np.array(V,np.int64)
                    u=u*(-206-90*np.sum(z[pair[0]]*z[pair[1]],axis=-1))
                    k=F(1,500)
                else:k=[bias,linear,None,F(-1,6)][d]
                scale=k*o*500**s*F(factorial(d),48*grid*prod(factorial(z)for z in Counter(P).values()))
                values=u[:,None]*X[b]
                # The common denominator depends on the contracted frequencies only.
                keys=qj[i]
                order=np.argsort(keys)
                start=np.r_[0,1+np.flatnonzero(np.diff(keys[order]))]
                collapsed=np.add.reduceat(values[order],start)
                for denom,q0 in zip(keys[order[start]],collapsed):
                    total+=q0*(scale/int(denom))
    return list(total),dict(sorted(scans.items()))
def weights():
    return {bytes.fromhex(h):F(round(x*10**12),10**12)for h,_,x in read(base.parent/'density_adjoint4','g')}
def low(root,H,names,xx):
    labels,st=hashes(H)
    idx0={h:i for i,h in enumerate(H)}
    q=read(root,'exact')
    tables=[]
    for name in names:
        v=(root/(name+'.i8')).read_bytes()
        assert sha256(v).hexdigest()==q[name]['output']
        tables.append(np.frombuffer(v,'<i8').reshape(-1,2))
    y=np.stack(tables)
    grid=1<<max(float(x).as_integer_ratio()[1].bit_length()-1 for x in xx.flat)
    X=np.array([[int(float(x)*grid)for x in item]for item in xx.T],object)
    keep={b'',bytes([Z]),least(Q4)}
    for n in range(2,7):
        rows=[h for h in H if len(h)==n]
        keep.update([rows[0],rows[-1],rows[2*len(rows)//3],bytes([Z])*n])
        for seq in y:
            v=max(rows,key=lambda h:abs(int(seq[idx0[h],0])))
            keep.add(v)
    report={}
    stage={}
    for h in sorted(keep,key=lambda h:(len(h),h)):
        vals,s=entry(h,X,grid,labels,st)
        if not h:stage['constant']=vals
        else:
            w=mass(h)
            for (c,e),t in zip(y[:,idx0[h]],vals):
                mid,err=int(c),int(e)
                # sign(c)*t*sqrt(w) must lie in [|c|-e,|c|+e] on the common grid.
                u=t*t*w*10**32
                assert u<=(abs(mid)+err)**2
                if abs(mid)>err:assert mid*t>0 and u>=(abs(mid)-err)**2
        report[h.hex()]=s
        print(h.hex(),s,flush=True)
    center=stage['constant'].copy()
    radius=[F()]*4
    # Pair the normalized rounded action with g, including its direct constant.
    for h,a in weights().items():
        if not h:continue
        z=a/prod(Q[i]for i in h)
        w=mass(h)
        g=abs(z)*10**30
        root0=isqrt(int(g*g/w))
        for i,(v,b) in enumerate(y[:,idx0[h]]):
            center[i]+=F(int(v)*root0*(1 if z>=0 else -1),10**46)
            radius[i]+=F(int(b)*(root0+1)+abs(int(v)),10**46)
    checks={}
    for k,c,e,b in zip(names,center,radius,stage['constant']):
        chosen=F(q[k]['upper'])
        print(k,float(chosen-c),float(e),q[k]['error'])
        assert c+e<chosen<c+F(1,10**12)
        checks[k]=dict(exact_constant=str(b),center=float(c),radius=float(e),stored=float(chosen))
    print(checks,flush=True)
    return dict(rows=len(report),preimages=report,checks=checks)
if __name__=='__main__':
    root=Path(sys.argv[1])
    save('low',low(root,*inputs(root)))

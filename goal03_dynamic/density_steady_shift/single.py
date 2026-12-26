"""Schur comparison for the signed Gram of Re(P_4) seen as one vs three legs."""
from sparse import *
def signed(W):
    waves=sorted(p.K)
    ix={k:i for i,k in enumerate(waves)}
    D=10**21
    mac={}
    for h,t in W.items():
        if not t:continue
        H=tuple(ix[v]for v in h)
        assert sorted(H)==list(H)
        count=prod(fac(u)for u in Counter(H).values())
        x=t*count/48
        x2=x*x/prod(p.q[k]for k in h)
        keys={}
        for j,i in enumerate(H):
            if j and i==H[j-1]:continue
            T=H[:j]+H[j+1:]
            m=6//prod(fac(u)for u in Counter(T).values())
            if m not in keys:keys[m]=d.ceil(up(m*x2)*D)*(1 if x>0 else -1)
            for a,b in ((i,T),(122-i,tuple(122-z for z in reversed(T)))):
                c=mac.setdefault(b,[])
                assert all(y!=a for y,v in c)
                c.append((a,keys[m]))
    M=[[0]*123 for _ in waves]
    E=[[0]*123 for _ in waves]
    for l in mac.values():
        assert len(l)<=2
        for i,a in l:
            for j,b in l:
                M[i][j]+=a*b
                E[i][j]+=abs(a)+abs(b)
    A=[[abs(u)+v for u,v in zip(m,e)]for m,e in zip(M,E)]
    x=[1]*123
    for _ in range(64):
        z=[sum(a*b for a,b in zip(w,x)) for w in A]
        top=max(z)
        x=[max(1,t*10**25//top)for t in z]
    return max(F(sum(a*b for a,b in zip(w,x)),D**2*t)for w,t in zip(A,x))
def run3():
    ref=json.loads((here/'sparse.json').read_bytes())
    a=F();rows={}
    for k,W in p.polys():
        z=str(p.K[k]); words={i:v for i,v in W.items()if len(i)==4}
        b=signed(words)
        old=[F(x)for x in ref['rows'][z]['strips']]
        print(z,'gain',float(b/old[0]),flush=True)
        x,row=price(p.bins(words,k)[4],k,(min(old[0],b),old[1]))
        rows[z]=row
        a+=2*x
    q=F(ref['q'])
    return dict(rows=rows,p=text(up(a)),q=text(q),delta=text(2*up(a)+q))
if __name__=='__main__':
    assert __debug__
    data=run3()
    print(json.dumps(data,indent=1),flush=True)
    f=here/'single.json'
    if '--store'in sys.argv:
        with f.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert data==json.loads(f.read_bytes())

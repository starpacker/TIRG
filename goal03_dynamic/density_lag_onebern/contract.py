"""Purely integral audit for overlap constants and a second symmetric projection."""
from angular4 import *
from fractions import Fraction
def projected(D,y=1):
    tab=np.zeros((2*D+1,D+1),np.int64)
    for n in range(2,2*D+1):
        # For each length-n signed multiset of total 2, count subsets summing to 1.
        H=np.asarray([v for v in combinations_with_replacement(range(-3,4),n)if sum(v)==2*y],dtype='i4')
        for j in range(0,len(H),512):
            t=H[j:j+512]
            l=n//2
            c=np.zeros((len(t),l+1,6*l+1),np.int32)
            c[:,0,3*l]=1
            step=np.arange(6*l+1)
            ix=(step[None,:]-t[:,:,None])%(6*l+1)
            for k in range(n):
                h=min(l,k+1)
                c[:,1:h+1]+=np.take_along_axis(c[:,:h],ix[:,k:k+1],axis=2)
            tab[n,:l+1]=np.maximum(tab[n,:l+1],c[:,:,3*l+y].max(axis=0))
        for k in range(n//2+1,min(n,D)+1):tab[n,k]=tab[n,n-k]
    return tab
def exact(d0=11,y=1):
    Q=projected(d0,y)
    p={}
    for d in range(1,d0+1):
        a=profiles(d,y).astype('i8')
        for r in range(d+1):
            p[d,r]=np.unique(a[:,r,3*(d-r):3*(d+r)+1],axis=0)
    table={}
    for d in range(1,d0+1):
        for e in range(1,d+1):
            for r in range(e+1):
                n=d+e-2*r
                x=min(d-r,e-r)
                q=Fraction(int(Q[n,x]),comb(n,x))
                a,b=p[d,r].astype(float),p[e,r][:,::-1].astype(float)
                num=comb(d,r)*comb(e,r)
                best=Fraction(2);choice=None
                # a0*b0 over theta, plus sum of remaining product terms.
                if r==0:best=q;choice='inf'
                else:
                    scores=np.zeros(8,dtype='i8')
                    weights0=(8,9,10,12,16,24,32,64)
                    for j in range(0,len(a),384):
                        h=a[j:j+384]
                        zero=h[:,3*r,None]*b[None,:,3*r]
                        other=h@b.T-zero
                        for v,t in enumerate(weights0):
                            scores[v]=max(scores[v],int(np.max(other*t+8*zero)))
                    for t,v in zip(weights0,scores):
                        z=Fraction(int(v),t*num)*(1+q*Fraction(t-8,8))
                        if z<best:best=z;choice=str(Fraction(t,8))
                assert 0<=best<=1
                table[f'{d},{e},{r}']=[str(best),choice]
    return dict(count=Q.tolist(),overlap=table)
@cache
def matrix(D):
    report=json.loads((hereb/'contractions.json').read_bytes())
    q=np.zeros((D+1,D+1,2*D+1))
    for tag,(v,w)in report['overlap'].items():
        d,e,r=map(int,tag.split(','))
        if d>D:continue
        n=d+e-2*r
        a=comb(d,r)*comb(e,r)*factorial(r)
        q[d,e,n]=q[e,d,n]=a*sqrt(float(Fraction(v))*factorial(n)/factorial(d)/factorial(e))
    return q
def refined(E,p):
    if p==2:return np.sqrt(E.sum(axis=0))
    C=matrix(len(E)-1)
    t=min(1.,2-4/p)
    alpha=(p-1)/3 if p>=4 else 3**(t-1)
    U=np.sqrt(E*(alpha**np.arange(len(E)))[:,None])
    q=np.einsum('ijt,in,jn->tn',C,U,U,optimize=True)
    v=((q*q).sum(axis=0))**.25
    if p<4:v=v**t*np.sqrt((3.**(np.arange(len(E))*t))@E)**(1-t)
    return np.minimum(v,lag.circular(E,p))
if __name__=='__main__':
    p=hereb/('contractions2.json'if '--two'in sys.argv else 'contractions.json')
    q=exact(y=2 if '--two'in sys.argv else 1)
    if '--store'in sys.argv:
        with p.open('x')as h:json.dump(q,h,indent=1);h.write('\n')
    assert q==json.loads(p.read_bytes())
    data=np.load(hereb/'angles16.npz')
    for s,d in data.items():
        A=d.reshape(12,-1)**2
        x=lag.circular(A,4);y=narrow(A,4);z=refined(A,4)
        print(s,x.sum(),y.sum(),z.sum(),z.sum()/x.sum(),flush=True)

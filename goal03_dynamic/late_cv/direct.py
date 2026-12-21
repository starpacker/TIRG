"""Direct coupled-generator trial, fixed before access to the new rank family."""
import sys,os,json
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as F
from math import ceil,factorial
from itertools import product
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'force_cv'))
import costs as c
from costs import np,up,down,lb,ub,mass,eps,slope,ks,qs,times
sys.path.insert(0,str(here.parent/'hodge_force'))
from transfer import root,show
family=[(3600,3),(2200,6),(5400,1.5)]
directory=here.parents[1]/'goal03r21'
freeze='277b0d9d374ebc9f89f1c041393df65a4b2e1750bb49b71055a8eac0d1325321'


def stored():
    assert sha256((here/'FREEZE.md').read_bytes().replace(b'\r\n',b'\n')).hexdigest()==freeze
    path=directory/'static.npy'
    assert sha256(path.read_bytes()).hexdigest()=='73b9b76ecb342657418d1a127586a0ad92937d76473718a4a3f1c1f9cfb6ecbf'
    X=np.ascontiguousarray(np.load(path,allow_pickle=False).T)
    assert X.shape==(19,c.n) and X.dtype==np.float64 and np.min(X[6:16])>0
    assert down(np.min(X[18])-ub(eps+F('.119')))>ub(F('.479'))
    seed=(directory/'seed.txt').read_text(encoding='ascii').strip()
    assert seed=='64059aa2649cc490baee421591d697b314c86926a268536ef6effa76671ca526'
    # Identical 320 prefixes, 512 rows per prefix, and 123 real inputs per row
    # as evaluate.part and mixed.gsample. No continuation of any stream.
    ball=[k for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9]
    a=[i for i,k in enumerate(ball[:61]) if sum(x*x for x in k)==1]
    assert len(a)==3 and ball[61]==(0,0,0)
    use=a+[i+62 for i in a]
    rows=[]
    for j in range(320):
        stream=np.random.default_rng(np.random.SeedSequence(int(seed,16),spawn_key=(j,)))
        data=np.stack([stream.standard_normal(123) for _ in range(512)])
        rows.append(np.column_stack([abs(data[:,61])/np.sqrt(2.974),
                                      np.sqrt(np.sum(data[:,use]**2,axis=1)/11.974)]))
    raw=np.vstack(rows)
    return X,up(X+ub(eps)),up(raw.T+ub(eps)),sha256(raw.astype('<f8').tobytes()).hexdigest()


def powers(a,n):
    if n==0:return 1.
    if n==1:return a
    b=powers(a,n//2)
    x=b*b
    return x*a if n%2 else x


def radial(c6,c10):
    # Knots and midpoint-tangent lower minorants for combined powers.
    steps=[F(),F('.07')]
    while steps[-1]<120:
        old=steps[-1]
        ratio=F('1.046') if old<12 else F('1.085')
        steps.append(min(F(120),F(ceil(old*ratio*10000),10000)))
    def val(j,t):
        return F(c6)*t**(6+j)+F(c10)*t**(10+j)
    def floor(j):
        v=[val(j,t) for t in steps]
        for i in range(1,len(steps)):
            x,y=steps[i-1:i+1]
            m=(x+y)/2 if (x+y)/2<=(12*x)/11 else x
            for a,b in ((i-1,x),(i,y)):
                lin=sum(F(vv)*m**(k-1)*(m+k*(b-m)) for vv,k in ((c6,j+6),(c10,j+10)))
                v[a]=min(v[a],lin)
        assert min(v)>=0
        return np.array([lb(x) if x else 0. for x in v])
    return (np.array([ub(t) if t else 0. for t in steps]),floor(0),floor(2),
            np.array([ub(c6*t**4) for t in steps]),np.array([ub(F(c10)*t**8) for t in steps]))


def profile(s,P):
    # Fixed angular dissipation contribution 9 v P. Positive terms inflated.
    u=np.arange(321)/32
    v=np.arange(225)/32
    out=np.zeros((len(u),len(v),len(s)))
    knots=[F(i,40) for i in range(21)]+[F(i,20) for i in range(11,21)]
    reg=ub(root(F(1,216),4))
    for a,b in zip(knots,knots[1:]):
        x=u[:,None]+ub(root(1-a*a,2))*s
        y=v[:,None]+ub(b)*s
        y=np.maximum(y,1e-100)
        yroot=np.sqrt(y)*(1+1e-10)
        assert (yroot*yroot>y*(1+1e-11)).all()
        z=reg*powers(x,9)*(1+1e-10)
        y15=y*yroot
        cut=lb(9*F('.2')*a*a)*P*(1-1e-10)
        for i in range(0,len(u),16):
            block=z[i:i+16,None,:]*y15[None,:,:]-cut
            target=out[i:i+16]
            np.maximum(block,target,out=target)
    return out*(1+1e-10)


def force(X,Y,j):
    t=F(j,16)
    def poly(col):
        p=Y[col[-1]]
        for k in reversed(col[:-1]):
            p=up(Y[k]+up(float(t)*p)) if t else Y[k]
        return p
    D=poly(range(7,13))
    hs=poly((13,14,15))
    op=poly((6,14,15))
    if not j:
        f=down(X[16]-ub(eps))
        u=F()
        b=F('.005')
    else:
        b=F('.024') if t<=5 else F('.005')
        loss=81*F('.0006')*(1/(1-24*b)-1/F('.88'))
        f=down(X[18]-ub(eps+slope*t+loss))
        u=-1+loss*mass+(slope*mass-F('.04'))*t
    return D,up(hs*hs),up(op*op),f,u,b


def far(X,Y,G):
    D,h,o,*_=force(X,Y,128)
    H=up(up(h+up(8*o))+up(21*up(D*D)))
    assert H.max()<1_000_000 and G[0].max()+8*.58<10 and G[1].max()+8*.29<7
    # Uniform upper bound on S_(8y)/y^24, y>=1. For r>=120 the sum is negative.
    assert (F(1)+F(1,12))**11<3
    assert F('.015')*120**4>1_000_000+3*120**2
    for c6,c10 in family:
        assert F(c10)*F('.015')*120**F(1) >1
        assert 130**11+(c6*120**4+F(c10)*120**8)*(1_000_000+3*120**2)<10**25
    return [10**40]*len(ks)


def rank(X,Y,G,j,table,rad):
    s,P,B,S6,S10=rad
    R,h,o,f,u,b=force(X,Y,j)
    g0,z0=G
    t=j/16
    ga=ub(root(F(1)/mass,2))
    za=ub(root(F(1)/(9+mass),2))
    g=up(g0+up(t*ga))
    z=up(z0+up(t*za))
    # Split allowed joint displacement into two rectangles.
    g1=up(g0+up(up(t*ga)*ub(F('.8'))))
    z1=up(z0+up(up(t*za)*ub(F('.6'))))
    def idx(y):
        return np.ceil(y*32).astype(np.int64)
    gi,gj,zi,zj=map(idx,(g,g1,z,z1))
    assert gi.max()<len(table) and zi.max()<table.shape[1]
    # A data-dependent positive Young parameter. Only its range is essential.
    prop=R/(2.95*np.maximum.reduce([np.full(len(f),.18),R,.24*g*g]))
    rem=max(ub(F('.2001')),ub(-u/mass+F('.001')))
    delta=np.minimum(np.maximum(prop,.012),down(f-rem))
    vf=down(f-delta)
    assert delta.min()>0 and vf.min()>=ub(F('.2'))
    A=down(down(lb(mass)*vf)+lb(u))
    assert A.min()>0
    h=up(h+up(up(R*R)/down(4*delta)))
    C=up(h+up(4*o))
    D=up(h+up(8*o))
    neg=lb(b)*B
    res=[]
    for i in range(0,len(g),512):
        a=slice(i,i+512)
        hp=table[gi[a],zj[a]]
        if j:
            np.maximum(hp,table[gj[a],zi[a]],out=hp)
        pl=hp+C[a,None]*S6+D[a,None]*S10
        mn=A[a,None]*P+neg
        obj=pl*(1+1e-10)-mn*(1-1e-10)
        res.append(np.maximum(obj.max(axis=1),0.)*(1+1e-10))
    cost=np.concatenate(res)
    assert np.isfinite(cost).all() and cost.min()>0
    vals=-np.partition(-cost,ks)[ks]
    return [ceil(F(float(x))*10**15) for x in vals]


def report(trial=0):
    assert __debug__
    c.risk()
    count=len(ks)*(len(times)+1)*len(family)
    assert count/sum(F(20**i,factorial(i)) for i in range(100))<F('.000018')
    X,Y,G,ident=stored()
    endpoint=far(X,Y,G)
    rad=radial(*family[trial])
    table=profile(*rad[:2])
    rows=[]
    for j in times:
        rows.append(rank(X,Y,G,j,table,rad))
    rows.append(endpoint)
    result=c.integrated(F(10),rows)
    fee=root(F(result['cost'])**2,3)
    return dict(family=family,trial=trial,freeze=freeze,replayed_lengths_sha256=ident,
                risk='0.000018',cases=count,knots=len(rad[0]),bounds=result,
                L_three_halves_upper=show(fee),t_16=times,k=ks,q_1e4=qs,rank_1e15=rows)


if __name__=='__main__':
    print(json.dumps(report(int(sys.argv[1]) if len(sys.argv)>1 else 0),separators=(',',':')))

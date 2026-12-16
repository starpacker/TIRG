"""Very small probability remainder for the actual pupil row; no static samples."""
from pathlib import Path
from fractions import Fraction as F
import itertools as it
from collections import Counter
from math import comb
import sys,os
for key in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[key]='1'
import numpy as np
from mpmath import iv
iv.dps=45
R=iv.mpf
here=Path(__file__).resolve().parent
base=here.parent
sys.path.insert(0,str(base/'weakdual'))
import lensweak
def fr(x): return F(float(x))
def tensor_table():
    ar=np.load(base/'lens/forms.npz')
    d,cut,pairs=[ar[k] for k in ('d','cut','pairs')]
    # Canonical tuple disjointness of all raw words.
    word=np.column_stack([pairs[:,0]//124,pairs[:,0]%124,pairs[:,1]//124,pairs[:,1]%124])
    assert np.array_equal(word,np.sort(word,axis=1))
    assert np.unique(word,axis=0).shape==word.shape
    assert np.array_equal((word<123).sum(1),np.repeat(d,np.diff(cut)))
    denom=[]
    waves=np.array([p for p in it.product(range(-3,4),repeat=3) if sum(x*x for x in p)<=9])
    code=(waves+3)@np.array([13**2,13,1])
    assert not np.any(np.r_[waves,np.zeros((1,3))][word].sum(1))
    splits=[]
    for first,last,i in zip(cut,cut[1:],d):
        counts=[len(set(it.permutations(v[:i]))) for v in word[first:last]]
        # Cauchy after writing each commutative monomial in ordered tensor form.
        assert min(counts)==max(counts)
        r=int(i)//2
        bucket=Counter()
        for group in it.combinations(range(int(i)),r):
            lhs=word[first:last][:,list(group)]
            bucket.update(map(int,code[lhs].sum(1)))
        splits.append(bucket)
        denom.append(int(len(counts)**2*min(counts)*comb(int(i),r)))
    row,col=np.nonzero(ar['wick'])
    assert np.all(d[row]%2==d[col]%2)
    tables={
        'linear':['.0027','.000024','.0047','.00092','.0022'],
        'shift':['.0043','.00031','.0053','.0046','.0095'],
        'Z':['.0047','.00031','.0059','.0052','.011']}
    for key,bounds in tables.items():
        norm=[Counter() for _ in range(5)]
        upper=[F(0)]*len(d)
        w=ar['wick']
        c=np.max(abs(ar[key]),axis=1)
        for i,j in zip(row,col):
            upper[j]+=abs(fr(w[i,j]))*fr(c[i])
        for k,p,h,bucket in zip(d,upper,denom,splits):
            for id0,count in bucket.items():
                norm[k][id0]+=p*p*count/h
        norm=[max(t.values()) for t in norm]
        assert all(t<F(z)**2 for t,z in zip(norm,bounds))
        print('tensor',key,[round(float(x)**.5,8) for x in norm])
    assert np.max(abs(ar['LO']))<=1
    B=np.load(base/'adjoint/beta.npz')
    for v,b in zip(B['beta'],B['b']):
        assert min(v)>=0 and sum(map(fr,v))<F('1.001')
        assert np.all(b[v==0]==0)
        assert sum(fr(x)**2/fr(t) for t,x in zip(v,b) if t>0)<1
    return {k:list(map(R,v)) for k,v in tables.items()}
def weak_table():
    i,j,k,C,L,z,D,Q=lensweak.tables()
    wave=np.array([p for p in it.product(range(-3,4),repeat=3) if sum(x*x for x in p)<=9])
    assert np.all(wave[i]+wave[j]+wave[k]==0)
    assert len(set(zip(i,j,k)))==len(i) and np.all((i<=j)&(j<=k))
    # Bounds hold simultaneously over times, using coefficientwise maxima.
    bound=[F(0)]*123
    for x,y,z0,c in zip(i,j,k,abs(C).max(1)):
        mu=len(set(it.permutations((x,y,z0))))
        for index in (x,y,z0):
            bound[index]+=fr(c)**2/(3*mu)
    print('weak tensor',float(max(bound))**.5)
    assert max(bound)<F('1.1')**2
    assert abs(L).max()<.25 and abs(z).max()<.05
    assert abs(D).max()<.0051 and sum(fr(x)/fr(v) for x,v in zip(np.max(abs(D),axis=1),Q))<F('.02')
def price(tbl,t):
    h=R('.001')
    r=R(22)
    # All signed branches and parity combinations; y measured in full Fourier l2.
    F0=R('3.31')*t**2
    b=iv.sqrt(1+R('.004')*F0**2)
    M=b*iv.exp(R('.14'))
    m=t+h*R('.433')*t**3
    g=82*t+R('.433')*t**3
    noise=R('.045')*r+R('.10')
    y=m+noise
    delta=h*g+noise
    y4=t+R('2.60')*delta
    gy=82*y+R('.433')*y4**3
    J=R('2.45')*R('2.60')*delta**2*(t+2*y4)/6+h*(10+R('1.225')*y4*y4)*gy
    g9=10*t+R('.433')*t**3
    p=2*h+h*(g9+R('7.5'))*(2*t+h*(g9+R('7.5')))/6
    jj=h*J*(y+m+h*R('7.5'))/6
    low=p*(3+M*4)+M*jj
    S=M+b*(1+R('.304')*b)
    def run(key,x,der=False):
        return sum(c*(i*x**(i-1) if i else 0) if der else c*x**i for i,c in enumerate(tbl[key]))
    u=m*R('1.1')
    high=run('linear',t)+run('shift',t)+run('shift',u)+h*R('8.25')*run('shift',u,True)
    shock=S*(run('Z',t)+run('Z',y))
    amp=high+low+shock
    # Weak even-minus-one and odd trials.
    a=R('1.1')*t**3+R('.25')*t
    d=R('.0051')*t*t+R('.02')
    e=(a*a+R('.05'))/2+(a**4+R('.30')*a*a+R('.0075'))/24+d
    o=a*R('1.025')+a**3/6
    return R('1.001')*amp**2,64*amp*(2+e+o)
def guard():
    assert R('3.31')**2>R('.02')**2*81*337
    assert R('.433')**2*36>iv.sqrt(45)
    assert R('1.1')**2*(1-R('.002')*84)>1
    assert R('.045')**2>R('.002') and R('.127')**2>R('.016')
    assert R('2.45')**2>6 and R('2.60')**4>45
    assert iv.exp(-1)/4<R('.304')**2
    assert R('.127')**2*R('1.5')*iv.exp(-1)<R('.10')**2
    assert R(1)/8+R('.9')/64<R('.14')
    # Sum of absolute harmonic coefficients, incl. constant.
    assert R('.8')+R('.8')*(1+R('.224')+R('.8'))/(R('1.25')**2)*iv.pi**2/6<3
    tbl=tensor_table()
    weak_table()
    sq=main=R(0)
    for j in range(400):
        a,t=R(j)/40,R(j+1)/40
        w=iv.exp(t**2/2-a**4/24)
        sup,linear=price(tbl,t)
        sq=max(sq,w*sup)
        main=max(main,w*linear)
    assert sq<R('5000') and main<R('1.2729e9')
    assert 2*R(10)**4/12-R(10)**2>48
    print('weighted raw maxima',sq.b,main.b)
    return sq,main
def fee(p='1e-20',q='1e-22'):
    sq,main=guard()
    # Rho² has a chi-square distribution with 124 degrees of freedom.
    add=R(2)**62*iv.exp(-121)
    assert add<R('1.301e-34')
    print('Gaussian tail',add.b)
    raw2=sq*(R(p)+add)*10**12
    raw1=main*(R(q)+add)*10**6
    print('raw square and main',raw2.b,raw1.b)
    print('normalized square and main',(raw2/R('1.273')).b,(raw1/R('1.273')).b)
    return raw2,raw1
if __name__=='__main__':fee(*sys.argv[1:])


"""Outward rational refinement of 03R.16 on its original three rank events."""
from fractions import Fraction as F
from pathlib import Path
from math import comb,factorial as fac,isqrt,ceil
from hashlib import sha256
import contextlib,io,json,os,runpy
os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']='1'
import numpy as np
assert __debug__
root=Path(__file__).resolve().parents[2]
old=root/'goal03r16'
receipt=json.loads((root/'goal03_sigma/static/receipt.json').read_bytes())
def up(x):
    n=ceil(x*10**22)
    return f'{n//10**22}.{n%10**22:022d}' if n>=0 else '-'+up(-F(n,10**22))
def down(x):return up(F((x*10**22)//1,10**22))
def rt(x):return F(1+isqrt(ceil(x*10**48)-1),10**24)
def check(path):
    assert receipt['source_sha256'][path.relative_to(root).as_posix()]==sha256(path.read_bytes()).hexdigest()

def archives():
    for name in ('freeze.sha256','freeze.md','wick.py','THEORY.md','coarse.md','top.md','validation.txt'):
        check(old/name)
    for line in (old/'freeze.sha256').read_text().strip().splitlines():
        digest,name=line.split()
        assert sha256((root/name).read_bytes()).hexdigest()==digest
    unit=2**52
    J=359*unit
    total=bad=n=peak=0
    low=[0]*8
    high=[0]*8
    for i in range(32):
        file=old/'raw'/f'part{i:02d}.npz'
        check(file)
        with np.load(file,allow_pickle=False) as f:
            y=f['y']
            assert y.shape==(10000,3) and np.isfinite(y).all() and y.min()>=0
            assert y[:,0].max()<1 and y[:,1].max()<2
            for a in y[:,0]:
                x=int(a*unit);z=ceil(a*unit)
                peak=max(peak,z)
                for k in range(1,8):
                    low[k]+=x**k
                    high[k]+=z**k
            total+=sum(map(int,np.ceil(y[:,1]*unit)))
            n+=len(y)
            if i<2:
                c=f['center']
                assert np.isfinite(c).all() and c.shape==(10000,6)
                margin=np.column_stack(([2.6,.83,.65,.4]-c[:,:4],c[:,4:]))
                bad+=int((margin.min(axis=1)<=.0001).sum())
    assert bad==1 and n==320000
    assert 1100*399**19999*(399+20000)<400**20000
    q=F('2.8')
    w=q*q/2
    assert F('.3989')*q/(1+q*q)>(sum(w**j/fac(j) for j in range(81))+2*w**81/fac(81))/400
    p=F(total,n*unit)+F('.000001')
    assert p<F('.025') and (1-p/F('.025'))**2>F(14*1800,n)
    lower=(7+sum(F(low[k],k*J**k) for k in range(1,7)))/n
    upper=(7+sum(F(high[k],k*J**k) for k in range(1,7))+F(high[7],7*J**6*(J-peak)))/n
    def cap(x,m):
        assert 0<x<1
        return 359*sum((-1)**(j-1)*x**j/fac(j) for j in range(1,m+1))
    cl,ch=cap(lower,6),cap(upper,5)
    assert 0<ch-cl<F('1e-15')
    return n,p,cl,ch

def fourth():
    # Collatz upper for the Gram of h_i h_j in an unnormalised output basis.
    weights=[1]*5+[21,490]
    A=[[F() for _ in range(13)] for _ in range(13)]
    for i in range(7):
        for j in range(7):
            c={i+j-2*k:comb(i,k)*comb(j,k)*fac(k) for k in range(min(i,j)+1)}
            for r,v in c.items():
                for s,w in c.items():
                    A[r][s]+=F(v*w*fac(s),fac(i)*fac(j)*weights[i]*weights[j])
    v=[F(1)]*13
    for _ in range(32):
        y=[sum(a*b for a,b in zip(row,v)) for row in A]
        assert min(y)>0
        rho=max(x/z for x,z in zip(y,v))
        v=y
    rho=F(ceil(rho*10**12),10**12)
    shift=(weights[5]-1)*F('.006324')**2+(weights[6]-1)*F('.000538')**2
    return rho,shift

def mul(a,b):
    w=[F()]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):w[i+j]+=x*y
    return w
def shift(a,z):
    return [sum(x*comb(i,j)*z**(i-j) for i,x in enumerate(a) if i>=j) for j in range(len(a))]
def gauss(a,coeff):
    assert a>0 and min(coeff)>=0
    # I_n/I_(n-1) in [0,n/a]. Work backwards to enclose every ratio.
    m=50
    lo,hi=F(),m/a
    ratios={}
    for n in range(m-1,0,-1):
        lo,hi=n/(a+hi),n/(a+lo)
        ratios[n]=hi
    I=1/(a+lo)
    value=I*coeff[0]
    for n,c in enumerate(coeff[1:],1):
        I*=ratios[n]
        value+=I*c
    return value*F('.399')/sum((a*a/2)**k/fac(k) for k in range(90))

def analytic():
    w=[F(),F('.83'),F('.034')]
    v=[F(),F('.4'),F('.0201')]
    shells=(0,9,18,27,36,45,54,72,81)
    b=[F()]*5
    for k in shells:
        a=[F()]*5
        a[1]=F('.02')*(F('2.029')*k if k else 2)
        if k in (9,18,45):a[1]+=F('.095')*(k+F('2.974'))
        for j in range(3):
            a[j]+=w[j]*(F('.02')*k+F('.81')+F('5.2')/6)+3*F('1.30')*v[j]
        for j,(u,z) in enumerate(zip(mul(w,w),mul(v,v))):
            a[j]+=u/6+3*z
        b=[max(x,y) for x,y in zip(a,b)]
    beta=shift(b,F('1.6'))
    beta[0]=F('9.5')
    excess=[F('1.6')*x/F('.96') for x in mul(beta,beta)]
    excess[0]-=151
    assert excess[0]<0<sum(excess) and min(excess[1:])>=0
    lo,hi=F(),F(1)
    for _ in range(24):
        mid=(lo+hi)/2
        if shift(excess,mid)[0]<=0:lo=mid
        else:hi=mid
    c=shift(excess,lo)
    assert c[0]<=0
    c[0]=F()
    Y=gauss(F('4.4')+lo,c)
    D=4*(F('.02')*F('2.029')*81)**3*120**2/27*gauss(F(6),[F(),F(),F(),F(1)])
    r=(1+1/F('.6'))/(F('.96')*F('.64')**2)
    R=F('.000832')*rt(4*r**3/(27*72))
    return R,Y,D

def run():
    n,p,cl,ch=archives()
    gram,shift0=fourth()
    e=rt(14*gram/n)
    assert e<1
    m=(p+e*shift0)/(1-e)
    assert m<F('.025')
    wick=runpy.run_path(str(old/'wick.py'))
    with contextlib.redirect_stdout(io.StringIO()):
        tr,cross=wick['constants']()
    assert wick['lam']==F('.00165') and wick['b']==F('.824') and wick['r']==F('2.974')
    lam=F('.00165')
    threshold=-(wick['c0']+lam*tr-cross)/lam
    ky=F('.72')*lam
    high=F('0.00001138')
    assert threshold-high/ky<cl
    R,Y,D=analytic()
    out=dict(n=n,center_quantile='2.8',guarded_mean=up(p),gram=up(gram),offset=up(shift0),
             threshold=down(threshold),cap_interval=[down(cl),up(ch)],
             cap_required_below=up(threshold-high/ky),zero_tail_floor_ceiling=up(ky*(threshold-cl)),
             tails=dict(R=up(R),Y=up(Y),D=up(D)))
    for name,b in [('original_p2_threshold',F('.025')),('same_statistic_inversion',m)]:
        p4=gram*(b+shift0)**2
        P=p4/(4*135*F('.96')**2)
        total=ch+P+R+Y+D
        tri=lam*(total-threshold)
        out[name]=dict(p2=up(b),p4=up(p4),P=up(P),S=up(total),
                       T_upper=up(tri),K00_lower=down(-F('.72')*tri))
    return out
if __name__=='__main__':
    print(json.dumps(run(),indent=2))

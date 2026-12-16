"""Recreate only the pre-fixed block having the smallest observed absolute log gate.
Check all its saved row hashes, then recompute the critical gate at those binary64
arguments independently using unbounded Python integer polynomial convolutions.
"""
from pathlib import Path
import hashlib,sys
from fractions import Fraction as F
import series as s
import numpy as np
b=s.b
base=Path(__file__).resolve().parent
def chosen():
    order=[]
    for i in range(s.nb):
        with np.load(base/'parts'/('block%03d.npz'%i)) as ar:
            order.append((float(ar['min_abs_ell']),i,str(ar['sha'])))
    return min(order)
def exact(x,y):
    wave=list(map(tuple,b.force.wave.astype(int).tolist()))
    def add(k,l):
        return (k[0]+l[0],k[1]+l[1],k[2]+l[2])
    def sq(z):
        v={}
        for k,(a,c) in z.items():
            for l,(d,e) in z.items():
                m=add(k,l)
                u,w=v.get(m,(0,0))
                v[m]=(u+a*d-c*e,w+a*e+c*d)
        return v
    def Gnorm(z,zz):
        S=0
        for k,(a,c) in z.items():
            g=6*D*D*(1+9*sum(j*j for j in k))
            r,t=a*g,c*g
            for l,(d,e) in z.items():
                m=tuple(i-j for i,j in zip(k,l))
                u,w=zz[m]
                r+=d*u-e*w;t+=d*w+e*u
            S+=r*r+t*t
        return S
    D=max(float(v).as_integer_ratio()[1] for arr in (x.real,x.imag,y.real,y.imag) for v in arr)
    def encode(z):
        result={}
        for k,c in zip(wave,z):
            a,h=(F(float(v))*D for v in (c.real,c.imag))
            assert a.denominator==1 and h.denominator==1
            result[k]=(int(a),int(h))
        return result
    X,Y=encode(x),encode(y)
    A,B=sq(X),sq(Y)
    diff=sq({k:tuple(i-j for i,j in zip(Y[k],X[k])) for k in wave})
    T=sum(d*(t-a) for k in A for d,t,a in zip(diff[k],B[k],A[k]))
    return F(T,24*D**4)+F(Gnorm(X,A)-Gnorm(Y,B),4000*36*D**6)
def load_block(i):
    tmp,fn=b.force.prepare()
    best=[];pos=0
    def moment(x,y):
        nonlocal pos
        z=fn(x,y)
        if x is not y:
            a=abs(z[2]).argmin()
            if not best or abs(z[2][a])<abs(best[0][2]):
                best[:]=[(pos,int(a),float(z[2][a]),x[a].copy(),y[a].copy())]
            pos+=1
        return z
    rng=np.random.default_rng(np.random.SeedSequence(s.seed,spawn_key=(i,)))
    dig=hashlib.sha256()
    for _ in range(s.pages):
        Y,w=b.integrals(moment,rng,s.block)
        dig.update(Y.tobytes());dig.update(w.tobytes())
    return dig.hexdigest(),best[0]
def verify(data):
    e,i,hash0=chosen()
    assert e==abs(float(data['gate'])) and i==int(data['part']) and str(data['sha'])==hash0
    result=exact(data['x'],data['y'])
    error=abs(result-F(float(data['gate'])))
    print('min across all blocks',e,'part',i,'position',int(data['view']),int(data['row']))
    print('integer-convolution value',result)
    print('float value, difference',float(result),float(error))
    assert error<F(1,10**10)<e
if __name__=='__main__':
    if '--rebuild' in sys.argv:
        e,i,h=chosen()
        dig,(view,row,gate,x,y)=load_block(i)
        assert dig==h and e==abs(gate)
        np.savez_compressed(base/'nearest.npz',part=i,view=view,row=row,gate=gate,x=x,y=y,sha=dig)
    verify(np.load(base/'nearest.npz'))

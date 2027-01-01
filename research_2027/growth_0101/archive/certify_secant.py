"""Outward rational certificate on the stored R5 raw moments. No stochastic error claim."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import argparse, hashlib
import numpy as np
from replay import SOURCES

S=10**14


def root(x):
    k=isqrt((x.numerator*S*S)//x.denominator)
    return F(k,S), F(k+1,S)


def audit(data,beta,lo,hi):
    rows=[tuple(F(float(x)) for x in row) for row in data.reshape(-1,12)[:,[0,1,2,3,5]]]
    n=len(rows)
    m=sum(q for q,*_ in rows)/n
    a2=F(18,100)**2*3
    amin,amax=root(a2)
    z=J=chi=K=sf=sg=sf2=sg2=sfg=0
    for q,A,G,C,B in rows:
        Z=A+q*q
        z+=Z
        J+=(Z/6-beta)**2+(B+4*q*C+4*q*q*A)/36
        yy=(q-m)**2
        chi+=yy
        K+=yy*(A/6-beta+(q*q+m*q+m*m)/18)
        f=-m*A/6-C/18
        sf+=f
        sg+=G
        sf2+=f*f
        sg2+=G*G
        sfg+=f*G
    cross=sfg-sf*sg/n
    t=125*(sf2-sf*sf/n+2*max(amin*cross,amax*cross)+a2*(sg2-sg*sg/n))/n
    assert t>0
    L=(125*K/n-1)**2/t
    denom=z/n/6-beta+root(J/n)[1]
    assert denom>0
    U=125*chi/n-2/denom
    assert L>F(lo)>F(hi)>U
    print("R5",beta,"required >",lo,"and <",hi)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    folder=parser.parse_args().folder
    name,digest=SOURCES[5]
    path=folder/name
    if not path.exists():
        path=folder/'5'/'STATIC_DEVELOPMENT.npz'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==digest
    with np.load(path,allow_pickle=False) as data:
        obs=data['physical_scalar']
        for beta,lo,hi in [('.15625','5.1495','2.5848'),('.234','3.3239','1.8345')]:
            j,=np.where(data['taus']==-float(beta))[0]
            audit(obs[:,1,j],F(beta),lo,hi)

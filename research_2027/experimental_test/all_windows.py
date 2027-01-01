"""Post-selection deterministic certificates. Exact arithmetic after binary counting."""
from pathlib import Path
import json
import numpy as np
from distance import F,tv,pair,table
from motor_reader import load_motor
import sectors
import frozen

def certificate(words):
    w=list(map(F,words))
    n=sum(w)
    # Project onto stationary triples. Explicit minimizer for the strongest example.
    q=w.copy()
    if words==[37694,6096,668,13589,6096,8154,13582,13995]:
        q[3]-=F(14,3)
        q[5]+=F(7,3)
        q[6]+=F(7,3)
        assert tv(w,q)/n==F(7,149811)
    else:
        q[1]=q[4]=(w[1]+w[4])/2
        q[3]=q[6]=(w[3]+w[6])/2
        d=q[2]+q[3]-q[1]-q[5]
        q[2]-=d/2
        q[5]+=d/2
    assert sum(q)==n and min(q)>0 and q==[q[int(format(i,'03b')[::-1],2)] for i in range(8)]
    a,b,c=[pair(q,i,j) for i,j in ((0,1),(1,2),(0,2))]
    p=a[1]+a[3]
    assert a==b==table(n,p,a[1]) and c==table(n,p,c[1])
    r,s=[1-v[1]*n/(p*(n-p)) for v in (a,c)]
    assert 0<r<1 and r*r<s<r
    rho=F(11,16)
    weight=[0,F(-1,4),F(-1,2),rho+F(1,4),F(-1,4),F(-1,2),rho+F(1,4),-rho**2]
    def lower(z):
        return sum(x*y for x,y in zip(weight,z))/(n*(max(weight)-min(weight)))
    assert min(lower(w),lower(q))>F(712,10000) and tv(w,q)/n<F(63,100000)
    return dict(words=words,stationary=list(map(str,q)),r1=float(r),r2=float(s),
                projection_tv=float(tv(w,q)/n),raw_lower=float(lower(w)),stationary_lower=float(lower(q)))

def main():
    data=json.loads(Path('out/nord.json').read_text())
    x,y,hz=load_motor(Path('data/file2000res.npy.7z'))[20]
    assert hz==10000
    records=[]
    for n,o,k,score in data['records'][0]['hits']:
        a,b=[np.ravel(z[o:o+n]).astype(float) for z in (x,y)]
        u,v=[round(100*z.mean()) for z in (a,b)]
        s=sectors.bits(a-u/100,b-v/100)
        assert abs(sectors.evaluate(s,k)['L']-score)<1e-9
        s=s.astype(int)
        w=np.bincount(4*s[:-2*k]+2*s[k:-k]+s[2*k:],minlength=8)
        records.append(dict(start=o//10000,k=k,**certificate(w.tolist())))
    assert len(records)==7
    frozen.save(records,Path('out/all_windows.json'))
    for v in records:
        print(v['start'],*(round(100*v[key],7) for key in ('projection_tv','raw_lower','stationary_lower')))

if __name__=='__main__':main()

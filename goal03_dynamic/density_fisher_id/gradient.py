"""Stationary hidden gradient norms, via projected squares and exact low row control."""
from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_hist_static'))
from visible import *
from itertools import permutations
@cache
def rep(p):return tuple(sorted(map(abs,p)))
@cache
def word(H):return canon(bytes(idx[k]for k in H))
@cache
def blocks(p):
    assert p!=(0,0,0)
    lin=Counter();cross=Counter();sq0=Counter()
    pairs=[(j,diff(p,j))for j in q if diff(p,j)in q]
    if p in q:
        lin[b'']=1/q[p]
        lin[word((p,neg(p)))]+=1
        cross[bytes([61])]+=2/q[p]
        for j,l in pairs:cross[word((neg(p),j,l))]+=1
    for i,j in pairs:
        sq0[b'']+=2/(q[i]*q[j])
        sq0[word((i,neg(i)))]+=4/q[j]
        for k,l in pairs:
            h=tuple(sorted((i,j,neg(k),neg(l))))
            sq0[word(h)]+=1
    return lin,cross,sq0
def source(cam,s):
    wave=[modes[z]for z in ('adc'if cam=='A'else'ade')]
    obs=wave+[neg(i)for i in wave]
    agg=Counter()
    for k in obs:
        A=defect(k,s)
        for i in q:
            if i in obs:continue
            p=diff(k,i)
            a=F()
            if p in q:
                assert p!=i
                a=A[tuple(sorted((p,i)))]
                u=((K[i]-K[k])*q[i]+(K[p]-K[k])*q[p])/(50*(q[i]+q[p]+q[k]))
                assert a==2*((K[i]+K[p]-K[k])/F(100)-F('.412')+(s-1)*u)
            agg[rep(p),0]+=a*a
            agg[rep(p),1]-=a
            agg[rep(p),2]+=F(1,4)
    out=Counter()
    for (p,j),weight0 in agg.items():
        if weight0:
            for h,t in blocks(p)[j].items():out[h]+=weight0*t
    return out
def check():
    p=folder/'gradient.json'
    old=json.loads(p.read_bytes())if p.exists()else {}
    out={}
    for c in 'AB':
        out[c]={}
        for s,t in [(1,'plus'),(-1,'minus')]:
            r=source(c,s)
            z=solve(r,old[c][t]['trial']if old else None)
            z['gamma']=str(r[b''])
            z['orbits']=len(r)
            print(c,t,z['lower'],z['upper'],float(r[b'']),len(r),flush=True)
            out[c][t]=z
    if old:assert out==old
    else:
        with p.open('x')as f:json.dump(out,f,indent=1);f.write('\n')
if __name__=='__main__':check()

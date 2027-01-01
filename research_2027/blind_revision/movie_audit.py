"""Direct AVI packets, independent geometry, exact pairing, primal & dual TV."""
import subprocess, numpy as np,json
from pathlib import Path
from fractions import Fraction as F
from math import isqrt,pi
from sources import get_movie,save
from pair_check import equilibrium,bounds
from test3 import logmix

def replay(path):
    N=320400
    z=np.memmap(path,np.uint8,'r',offset=4108,shape=(N,680))
    assert np.all(z[:,:8]==list(b'00db\xa0\x02\x00\x00'))
    # Verify all raw packets against decoder, including top/bottom convention.
    args=['ffmpeg','-v','error','-xerror','-threads','1','-i',str(path),'-threads','1',
          '-pix_fmt','bgr24','-f','rawvideo','-fps_mode','passthrough','pipe:1']
    with subprocess.Popen(args,stdout=subprocess.PIPE) as p:
        for block in np.array_split(z,200):
            raw=block[:,8:].reshape(-1,14,16,3)[:,::-1]
            assert p.stdout.read(raw.size)==raw.tobytes()
        assert not p.stdout.read() and p.wait()==0
    args[args.index('bgr24')]='gray'
    gray=np.frombuffer(subprocess.check_output(args),np.uint8).reshape(N,224)
    # Integer mass proportional to the squared part above mean.
    y,x=np.indices((14,16)).reshape(2,-1)
    out=[]
    for block in np.array_split(gray,200):
        a=block.astype(np.int64)
        u=np.maximum(224*a-a.sum(axis=1)[:,None],0)**2
        u[u.sum(axis=1)==0]=1
        out.append(np.stack([u@x,u@y,u.sum(axis=1)],axis=1))
    X,Y,Z=np.vstack(out).T
    c=[int(round(100*np.mean(v/Z))) for v in (X,Y)]
    assert c==[712,631]
    a,b=X*100-c[0]*Z,Y*100-c[1]*Z
    hit=np.zeros(N,dtype=bool)
    for low in (.25,.49):
        high=low+.2
        # The only exact cardinal boundary is 1/4 turn.
        left=(a<=0 if low==.25 else b*np.cos(2*pi*low)>=a*np.sin(2*pi*low))
        right=b*np.cos(2*pi*high)<a*np.sin(2*pi*high)
        hit|=left&right
    return hit
def tv(w):
    n=sum(w)
    E,H,D,C,_,B,_,A=map(F,w)
    u=C+3*A/4
    v=u*u-C*C+A*D
    scale=10**26
    t=2*(u-F(isqrt(v.numerator*scale**2//v.denominator),scale))
    X=C-t/2
    r=X/A
    q=[E,H,D+3*t/4,X,H,B+t/4,X,A]
    assert min(q)>0 and sum(q)==n and q[2]+X==H+q[5]
    assert A*q[2]>=X*X and E*q[5]>=H*H
    assert sum(abs(a-b) for a,b in zip(q,w))==2*t
    wt=[0,-F(1,4),-F(1,2),r+F(1,4),-F(1,4),-F(1,2),r+F(1,4),-r*r]
    lo=sum(v*u for v,u in zip(w,wt))/(max(wt)-min(wt))
    assert F(48188176616,10**12)<lo/n<=t/n<F(48188176617,10**12)
    return [float(lo/n),float(t/n)]
def main():
    path,h=get_movie()
    v=json.loads(Path('movie.json').read_text())
    assert v['sha256']==h
    b=replay(path)
    w=np.bincount(4*b[:-2]+2*b[1:-1]+b[2:],minlength=8).tolist()
    y=b[1:-2]&b[2:-1]
    B=np.bincount(2-b[:-3][y].astype(int)-b[3:][y].astype(int),minlength=3).tolist()
    win=v['best']['best']
    assert w==win['words'] and B==win['B']
    P=[F(x,sum(w)) for x in w]
    assert bounds(P,P)[0]==0
    assert abs(logmix([w[7],w[3]+w[6],w[2]],1)-win['Tlog'])<1e-7
    assert abs(logmix(B,2)-win['Blog'])<1e-7
    a=dict(words=w,B=B,triplet_tv=tv(w),equilibrium_matching_all_pairs=list(map(str,equilibrium(P))))
    print(a)
    save('movie_audit.json',a)
if __name__=='__main__':main()

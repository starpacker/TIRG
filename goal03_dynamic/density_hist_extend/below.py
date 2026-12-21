"""Retain signed positive rows through degree six, also checking the entire 144 split."""
from pathlib import Path
import sys,gzip
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_hist_six'))
from control6 import Solver,load,old,F,Q,Z,json,isqrt
from hashlib import sha256
D=10**16
def scaled(w,x,err,den):
    t=isqrt(x*x*w*D*D//(48*den*den))
    e=isqrt(err*err*w*D*D//(48*den*den))+2
    assert max(t,e)<2**60
    return (t if x>=0 else -t),e
def extra(m,c,t):
    q=load('density_hist_join/trial')
    trial=q[c][t]
    assert q['keys']==[h.hex()for h in m.columns]
    seq=m.vector(c,t)
    shift,y=m.apply(trial)
    sq=[[0,0]for j in range(7)]
    pos=[];neg={}
    for h,w,(x,r),s in zip(m.rows,m.weights,seq,y,strict=True):
        a=x+s
        rate=sum(Q[k]for k in h)
        assert rate!=72000
        i=int(rate<72000)
        sq[len(h)][i]+=w*(abs(a)+r+2)**2
        if i:neg[h.hex()]=[w,a,r+2]
        else:pos.append(scaled(w,a,r+2,Z))
    cost=[[F(v,48*Z**2)for v in row]for row in sq]
    meta=load('density_hist_band/low6')[c][t]
    assert [old.out(sum(row))for row in cost]==load('density_hist_join/checked')[c][t]['low']
    assert dict(neg=neg,high=str(sum(v[0]for v in cost)),den=Z)==meta
    return pos
def run(work):
    import numpy as np
    m=Solver()
    words=[h for h in m.rows if sum(Q[k]for k in h)>72000]
    buf=b''.join(bytes([len(h)])+h for h in words)
    assert len(words)==176058
    print('words',sha256(buf).hexdigest(),flush=True)
    mat=np.zeros((4,len(words),2),dtype='i8')
    for j,c in enumerate('AB'):
        for i,t in enumerate(('plus','minus')):
            mat[2*j+i]=extra(m,c,t)
            print(c,t,flush=True)
    for tag,blob in [('words',buf),('basis',mat.tobytes())]:
        p=work/(tag+'.bin')
        if p.is_file():assert p.read_bytes()==blob
        else:
            with p.open('xb')as f:f.write(blob)
        print(tag,sha256(blob).hexdigest())
if __name__=='__main__':run(Path(sys.argv[1]))

"""Integer enclosure using a common residual for the first five ranks and J's terminal."""
from source import *
import tempfile
from collections import defaultdict
from heapq import heappush,heapreplace
from math import isqrt
import post
sys.path.insert(0,str(base.parent/'density_peak'))
from account import baseline,lo,hi
def norm(x):
    t=10**24
    return F(isqrt(ceil(x*t*t))+1,t)
def certify(work,cols,meta,trial):
    assert meta['controls']==len(cols)
    assert [h.hex() for h in cols]==[h for h,x in trial]
    X=[int(x) for h,x in trial]+[U]
    e=len(X)+ceil(F(sum(abs(x)for x in X[:-1])+U*meta['source_width'],P))
    nh,ng,nz,out=Counter(),Counter(),Counter(),Counter()
    mean=F()
    available=set(cols)
    # Keep a diagnostic of the energy outside the trial span.
    top=[]
    diagnostic='--diagnostic' in sys.argv
    Z=bytes([c.Z])
    if diagnostic:
        outputs=[(work/('d'+str(j))).open('xb',buffering=65536) for j in range(128)]
        save=struct.Struct('=16s16sH')
    for pos in range(jo.NFILES):
        raw=defaultdict(int)
        with (work/str(pos)).open('rb') as fp:
            for H,i,b in jo.records(fp):
                x=X[i]
                raw[H]+=x*(b+int(x<0))//P
        mean+=F(raw.pop(b'',0),U)
        for H,z in raw.items():
            m=len(H)
            y=abs(z)+e
            num=grid*y*y*c.mul(H)*500**m
            den=U*U*c.orbit(H)*prod(c.q[k] for k in H)
            ds=c.rate(H)*den
            v=(500*num+ds-1)//ds
            if diagnostic:
                # Store signed Gaussian amplitudes for a separate spectral test.
                u=H.replace(Z,b'')
                level=c.rate(H)
                assert level%1==0
                t=isqrt((num//grid)*10**36//den)
                key=bytes([m-len(u)])+bytes(i+1 for i in u)
                outputs[zlib.crc32(u)%128].write(save.pack(key,(-t if z<0 else t).to_bytes(16,'little',signed=True),m))
            nh[m]+=v
            ng[m]+=(num+den-1)//den
            nz[m]+=1
            if H not in available:
                out[m]+=v
                if len(top)<12000:heappush(top,(v,H))
                elif (v,H)>top[0]:heapreplace(top,(v,H))
        del raw
        if pos%32==31:print('exact bins',pos+1,flush=True,file=sys.stderr)
    if diagnostic:
        for fp in outputs:fp.close()
    H=norm(F(sum(nh.values()),grid))
    G=norm(F(sum(ng.values()),grid))
    inf=read('density_high/summary')['bands']['144']
    fee=min(H*norm(F(inf['energy'])),G*F(inf['sigma']))
    p=F(read('density_current/price')['history'])
    info=dict(scale='1e-6',source=meta,error_units=e,output_orbits=sum(nz.values()),
          orbits=dict(sorted(nz.items())),negative=hi(H),rms=hi(G),
          negative_squared={k:hi(F(v,grid))for k,v in sorted(nh.items())},
          missing_directions_squared={k:hi(F(v,grid))for k,v in sorted(out.items())},
          center=[lo(mean),hi(mean+F(e,U))],fee=hi(fee),history=hi(p),
          joint=[lo(mean-fee-p),hi(mean+F(e,U)+fee+p)],
          partial_lower={k:lo(v+mean-fee-p)for k,v in baseline().items()},
          full_sign=None,other_histories_unpriced=True,gate_D=False,reopen=False)
    top.sort(reverse=True)
    info['top_sq']={k:hi(F(sum(v for v,h in top[:k]),grid)) for k in [100,500,1000,3000,6000,12000]}
    if '--diagnostic' in sys.argv:(work/'top.json').write_bytes(json.dumps([(h.hex(),v)for v,h in top]).encode())
    return info
def run():
    trial=read('density_overlap/trial')
    coeff,cols=selection()
    if '--scratch' in sys.argv:
        work=Path(sys.argv[sys.argv.index('--scratch')+1])
        return certify(work,cols,json.loads((work/'meta.json').read_bytes()),trial)
    with tempfile.TemporaryDirectory(prefix='tirg-ov-')as root:
        work=Path(root)
        meta=assemble(work,cols,coeff)
        return certify(work,cols,meta,trial)
if __name__=='__main__':print(json.dumps(run(),indent=1))

"""Fixed B weights and 5th degree coefficient trial, with all nonconstant ranks enclosed."""
from tri_source import *
import runpy,hashlib
from math import prod,factorial,ceil,isqrt
sys.path.insert(0,str(place.parent/'density_phase_lowround'))
low=runpy.run_path(str(place.parent/'density_phase_lowround/check.py'))
trialunit=10**15*2**58
def upper(x):
    return tr.fmt(x)
def cost(x):
    with gr.library('../density_phase_lag/shift')as lib:
        L,S,info=reduce(lib)
    D=Counter(L)
    for k,v in S.items():
        if k<7<<56:D[st.decode(k)]+=F(v,trialunit)
    assert set(D) and all(len(k)<=6 for k in D)
    with gr.library('../density_phase_lowround/integer')as lib:
        H,sizes,B,_,_=low['activate'](lib,x)
    assert all(not y or len(t)<=5 for t,y in zip(H,x))
    low['exact_low'](x,H,B)
    assert set(D)<=set(H)|{b''}
    q0,r0=low['view'](B,len(H))
    level=low['scale']
    center=[D[b'']+F(q0+u*r0,level)for u in (-1,1)]
    counter=Counter()
    for j,h in enumerate(H):
        z,r=low['view'](B,j)
        z=ceil(abs(z+level*D[h]))
        counter[tuple(sorted(c.q[i]for i in h)),sizes[j]]+=c.mul(h)*(z+r)**2
    parts=[F()for i in range(8)]
    for (freqs,o),v in counter.items():
        d=len(freqs)
        parts[d]+=F(v*500**(d+1),level**2*o*prod(freqs)*sum(freqs))
    # The seventh rank only sees the 5 -> 7 uncontracted cubic branch.
    keys=np.asarray(sorted(k for k in S if k>=7<<56),dtype='u8')
    assert all(int(k)>>56==7 for k in keys)
    U=1<<40
    V=np.array([(S[k]*U)//trialunit for k in keys.tolist()],dtype='i8')
    A=np.rint(x*U).astype('i8')
    assert np.max(np.abs(x))<30000 and x.dtype==np.float64
    with gr.library('../density_tri_lag/rank7')as lib:
        a=gr.st.Matrix()
        first=a.cols[1:]
        raw=b''.join(h.ljust(7,b'\0')+bytes([len(h)])for h in first)
        assert lib.setup(len(first),raw,0.,0.)==len(H)
        lib.evaluate.argtypes=[ct.c_int]+[ct.c_void_p]*4
        out=ct.create_string_buffer(16)
        rc=lib.evaluate(len(keys),keys.ctypes.data,V.ctypes.data,A.ctypes.data,out)
        assert rc==0,rc
        parts[7]=F(int.from_bytes(out.raw,'little'),U*U)
    energy=F(tr.load('density_outer/combined.json')['normalization']['energy'])
    err=tr.sq(sum(parts)*energy)
    # Independent of zero counts: all possible cross contractions for 3 vs 4.
    # Per endpoint factor use the actual unpaired frequency sum, at most 2*69.
    base=0
    for i in range(3):
        m=[len(tr.marked(W,1))+1 for W in ((modes[i],),modes[:i]+modes[i+1:])]
        base+=prod(m)
    assert base<10**7
    # At most 73 partial bijections of a triple to a quartet.
    # Source weights have an extra factor two. Individual orbital basis L2 <= 3.
    source_error=F(5,10**12)*2*73*base*6
    # Rounding of the three camera rescalings; bound the sum of orbital expectations.
    # Use the absolute mass before combining the three current orientations.
    orig=sum(abs(x)for p in steady()for x in p.values())
    weight_error=(orig+2*sum(F(u['absolute_grid'],2**58)for u in info))*F(6,10**15)
    loss=err+source_error+weight_error
    return dict(x_sha256=hashlib.sha256(x.tobytes()).hexdigest(),terms=info,
            raw_pair_bound=base,rank7=len(keys),center=[tr.fmt(center[0],False),upper(center[1])],
            negative=[upper(tr.sq(t))for t in parts[1:]],residual_cost=upper(err),
            source=upper(source_error),weight=upper(weight_error),
            static=[tr.fmt(center[0]-loss,False),upper(center[1]+loss)])
if __name__=='__main__':
    with np.load(place/'trial.npz')as f:obj=cost(f['c'])
    print(json.dumps(obj,indent=1))
    if (place/'exact.json').is_file():assert obj==json.loads((place/'exact.json').read_bytes())

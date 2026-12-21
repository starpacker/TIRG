"""True B triad: keep the existing h*w_i/I_i weights but use the q_i comparison OU."""
from pathlib import Path
from itertools import combinations
import sys,ctypes as ct
place=Path(__file__).resolve().parent
sys.path.insert(0,str(place.parent/'density_phase_lag'))
import static_lag as st
from static_lag import F,q,tr,np,json,gr,Graph,Counter,c
modes=((1,0,0),(1,1,0),(-2,-1,0))
slots=bytes(c.id0[t]for t in modes)
assert not sum(c.w[i]for i in slots)
weights=list(map(F,['-.115','-.195','-.92']))
freq=sum(q[k]for k in modes)
def start(i):
    P=Counter()
    x=slots[i];R=slots[:i]+slots[i+1:]
    for degree in range(3):
        for subset in combinations(range(2),degree):
            C=bytes(R[j]for j in subset)
            A=c.without(R,subset)
            for n in range(4-degree):
                for H,v in c.vertex(x,C,n):P[c.canon(A+H)]+=v
    return P
def steady():
    base=[start(i)for i in range(3)]
    L=Counter()
    for p in base:L.update(p)
    h=c.canon(slots)
    b=L.copy()
    b[h]-=c.rate(slots)*(c.B//500)
    assert b==c.column(h)
    return [{k:2*10**6*F(P[k]*c.rate(slots)-L[k]*c.q[t],c.B*c.rate(slots))
             for k in set(P)|set(L)} for P,t in zip(base,slots)]
def time(i):
    a=q[modes[i]];b=freq-a
    K=tr.kernels(a,b)[0]
    f=a+F('.026')
    I=tr.kernels(f,81-f)[0]
    # Positive |w| rescaling interval.
    r=-weights[i]
    return a,b,K,(r*K[0]/I[1],r*K[1]/I[0])
def one(lib,i):
    a,b,K,weight=time(i)
    def data(W):
        H=[W];coef=[[0,0]]
        for h,v in sorted(tr.marked(W,1).items()):
            if not v:continue
            H.append(h)
            assert abs(v)<5
            lo,hi=tr.simplex(a,b,sum(q[p]for p in h))
            lb=lo*500000/K[1];ub=hi*500000/K[0]
            s=round((lb+ub)*2**51)
            assert 0<s<1100*2**52 and max(abs(v-s)for v in (lb*2**52,ub*2**52))<1
            coef.append([round(v*2**58),s])
        return b''.join(bytes(c.id0[p]for p in h).ljust(7,b'\0')+bytes([len(h)])for h in H),np.asarray(coef,'i8')
    return st.create(lib,(data((modes[i],)),data(modes[:i]+modes[i+1:])))
def reduce(lib):
    # Keep exact integer sums for the integrated high-polynomial source and rational low terms.
    src=Counter()
    S=Counter()
    rec=[]
    level=10**15
    for i,P in enumerate(steady()):
        a,b,K,(wl,wh)=time(i);wi=-round(level*(wl+wh)/2)
        assert wh-wl<F(1,level) and max(abs(u*level+wi)for u in [wl,wh])<1
        keys,Z,n=one(lib,i)
        total=0
        for k,y in zip(keys.tolist(),Z):
            v=int.from_bytes(y.tobytes(),'little',signed=True)
            total+=abs(v)
            S[k]+=2*wi*v
        for k,v in P.items():src[k]+=F(wi,level)*v
        rec.append(dict(n=n,a=str(a),b=str(b),weight=wi,level=level,absolute_grid=total))
    return src,S,rec
def forward(out):
    with gr.library('../density_phase_lag/shift')as a:
        L,S,d=reduce(a)
        P=Counter({k:float(v)for k,v in L.items()})
        for k,v in S.items():
            if k<7<<56:P[st.decode(k)]+=v/(10**15*2**58)
        M=Graph(a)
        trial=gr.solve(gr.st.Matrix())
        mu,y=trial(P)
        z=np.r_[y,np.zeros(M.n-M.m)]
        r,w=M.apply(z)
        defect=np.linalg.norm((M.vec(P)+w)*M.lhs)
        hi={k:v for k,v in S.items()if k>=7<<56}
        if out:
            with (out/'solution.npz').open('xb')as f:np.savez(f,c=z)
            with (out/'tri.npz').open('xb')as f:np.savez(f,keys=np.asarray(sorted(hi),'u8'),
                value=np.asarray([hi[k]/(10**15*2**58)for k in sorted(hi)]))
        return dict(counts=d,sizes=[len(L),len(S),len(hi)],six=defect,mu5=mu,
           maxx=max(abs(z)),max_hi=max(abs(v)for v in hi.values())/(10**15*2**58))
if __name__=='__main__':print(json.dumps(forward(Path(sys.argv[1])if len(sys.argv)>1 else None),indent=1))

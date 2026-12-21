"""Probe the moving Wick contact map on a small deterministic basis over all time geometries."""
from equal import *
def bases():
    geo=set()
    for T in t.g.weights():
        for j in range(max(T)):
            for l in range(j+1):
                for split in range(4):
                    if T[split]<=j:continue
                    for i in range(4):
                        if T[i]>l:continue
                        label=[]
                        for v,k in enumerate(legs):
                            pos=-3 if v==split else -2 if v==i else -1 if T[v]>j else max(0,T[v]-l)
                            label.append((k,pos))
                        m=any(pos>0 for k,pos in label)
                        for cell in ({j-l,j-l-1}if not m and j>l else {j-l}):
                            geo.add(('middle'if m else 'lag',cell,t.canonical(tuple(label))))
    lag=defaultdict(dict)
    for n,(kind,cell,label)in enumerate(sorted(geo)):
        k,=[a for a,r in label if r==-3]
        d={e for p,u,e in pairs(k) if any(pos>=-1 and neg(a)in(p,u)for a,pos in label)}
        d.add(min(e for p,u,e in pairs(k)))
        R=sum(q(a)for a,r in label if r in (0,-2))
        for e in d:
            f=F((-1)**n*(n+1),117)
            # Unit positive frame part with a distinct signed weight per input cell.
            b=11000+((n*337+e*173)%38000)
            if kind=='middle':row={(0,b,0):f,(-R,b,0):-f}
            else:row={(0,b,0):f,(0,b,1):-f/2}
            lag[kind,cell,label][e]=row
    return lag
def run():
    lag=bases()
    S,K,n=t.push(lag)
    z,wt=np.polynomial.legendre.leggauss(11)
    z=(z+1)/2
    wt=wt/2
    D=250000.
    def val(P,u):
        return sum(float(a)*np.exp((x+y*u)/D)*u**l for (x,y,l),a in P.items())
    error=0.
    count=0
    hits=Counter()
    terminal=Counter()
    for w in [0.,.125,.5,.875]:
        out=defaultdict(Counter)
        for (kind,j,label),channels in lag.items():
            k,=[a for a,r in label if r==-3]
            mark,=[a for a,r in label if r==-2]
            obs=[(a,r)for a,r in label if r>=-1]
            R=sum(q(a)for a,r in label if r in (0,-2))
            mid=sorted({b for a,b in label if b>0})
            assert len(mid)<=1
            for l in range(j+1):
                st=w if l==j else 0.
                u=st+(1-st)*z
                x=j+u[:,None]
                if mid:
                    # Conditional on the translated y: if the middle has stopped
                    # the integral is in t=l+w, otherwise t=y+l+w.
                    cut=1. if l>=mid[0] else min(1,mid[0]-l-w)
                    y=z[None,:]*cut
                    pr=wt[None,:]*cut*(R/D)*np.exp(-R*y/D)/(-np.expm1(-R/D))
                else:y=np.array([[0.]]);pr=np.array([[1.]])
                before=not mid or l<mid[0]
                time=l+w+(y if before else 0.)
                moved=[s==-1 or s>l for a,s in obs]
                U=t.canonical(tuple((a,-1 if s>l else s)for a,s in label))
                key=('lag'if before else 'middle',l,U)
                obs_t=[x if s==-1 else s if s>0 else y for a,s in obs]
                for d,row in channels.items():
                    factor=val(row,u)[:,None]*wt[:,None]*(1-st)*pr
                    v0=[(p,r)for p,r,e in pairs(k)if d==e]
                    p,r=v0[0]
                    for rank in (1,3,5):
                        normal=(q(p)+q(r)+m*rank)*(x-time)
                        for ix,(a,s)in enumerate(obs):
                            if moved[ix]:normal=normal+q(a)*(obs_t[ix]-time)
                        integral=np.sum(factor*np.exp(-normal/D))
                        out[key][d,rank,0]+=integral/250
                        if not w and not l:terminal[q(k),q(mark),d,rank,0]+=integral
                        # For each opposite, evaluate the OU two-leg Wick
                        # covariance with its true earlier stopping argument.
                        for ix,(a,s)in enumerate(obs):
                            match=[b for p0,r0 in v0 for b in (p0,r0)if b==neg(a)]
                            if not match:continue
                            assert len(match)==1
                            if not moved[ix]:
                                if not w and not l:
                                    terminal[q(k),q(mark),d,rank,q(a)]+=integral
                                    hits['already_at_y']+=1
                                continue
                            # Remove the two free attenuations and insert
                            # exp(-q(a) (x-r_a)), the full OU covariance.
                            extra=normal-q(a)*((x-time)+(obs_t[ix]-time))+q(a)*(x-obs_t[ix])
                            shortened=np.sum(factor*np.exp(-extra/D))
                            out[key][d,rank,q(a)]+=shortened/250
                            if not w and not l:terminal[q(k),q(mark),d,rank,q(a)]+=shortened
                            if not w:hits['middle' if s>0 else 'cut']+=1
        assert set(out)==set(K)
        for k,r in K.items():
            assert set(r)==set(out[k])
            for ch,y in r.items():
                error=max(error,abs(val(y,w)-out[k][ch]))
                count+=1
    assert set(terminal)==set(S)
    e0=max(abs(sum(float(v)*np.exp(j/D)for j,v in row.items())-terminal[k])for k,row in S.items())
    assert error<3e-10 and e0<3e-10,(error,e0)
    return dict(geometries=len(lag),channels=sum(len(w)for w in lag.values()),probes=count,
                hits=dict(hits),dynamic_abs=float(error),endpoint_abs=float(e0))
if __name__=='__main__':print(json.dumps(run(),indent=1))

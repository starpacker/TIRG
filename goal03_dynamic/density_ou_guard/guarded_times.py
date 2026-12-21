"""Spectral residual of the actual nine-column interpolation against fixed T."""
import os,sys
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'density_insert'))
sys.path.insert(0,str(root.parent/'density_insert_contact'))
import sample as old
import blocks as block
from sample import np,f,idx,code,grid,base,sha256,groups,paths,json,hdtype,rawrow,csr_matrix
from functools import lru_cache as cache_
from functools import cache
from decimal import Decimal as d,getcontext
from collections import defaultdict
getcontext().prec=64
def atan(n):
    return sum(d(-1)**i/d(2*i+1)/n**(2*i+1)for i in range(64))
pi=16*atan(5)-4*atan(239)
def cos(t):
    u=x=d(1)
    for j in range(1,57):
        x*=-t*t/(2*j*(2*j-1))
        u+=x
    return u
@cache
def wave(n):
    x=[cos(pi*(2*i+1)/(2*n))for i in range(n)]
    def rec(t):
        z=[d(1),t]
        for i in range(2,n):z.append(2*t*z[-1]-z[-2])
        return z
    a=[rec(t)for t in x]
    U=np.array([[(1 if i==0 else 2)*a[j][i]/n for j in range(n)]for i in range(n)],object)
    return x,U
def disc(vals,n):
    return wave(n)[1]@np.array(vals,object)
def rates(q):return d(old.z.q(q))/1000
@cache
def wd(p,E,j,t,n):
    N=old.f.Nodes(10)
    x=d(p)+d(float(N.u[t]))
    ri=E[j][1];I=rates(E[j][0])
    h=d('.004')
    R=E[:j]+E[j+1:]
    legs=[(rates(i),x-v)for i,v in R]
    end=x-ri
    breaks=sorted({x-r for _,r in R if r>ri})+[end]
    W=(378 if n==23 else 294)
    lam=[W*(1+v)for v in wave(n)[0]]+[d(0)]
    y=-sum(rates(i)*(x-r)for i,r in E)
    T=np.empty((1<<len(R),n+1),object)
    for m in range(len(T)):
        for l,r in enumerate(lam):
            pos=start=d(0)
            for stop in breaks:
                b=y+2*sum(q*a for k,(q,a)in enumerate(legs)if (m>>k)&1 and a<=start)
                slope=(I-r)+2*sum(q for k,(q,a)in enumerate(legs)if (m>>k)&1 and a>start)
                assert d('1e-6')<abs(slope)<1100
                s=h*(b+start*slope);u=h*(b+stop*slope)
                assert -20<s<5 and -20<u<5
                pos+= (u.exp()-s.exp())/slope
                start=stop
            T[m,l]=pos*d(float(N.w[t]))
    return T
def coeffs(p,E,j):
    a=defaultdict(list)
    anchor=E[j][0]
    B=tuple(b for b,t in E[:j]+E[j+1:])
    for t0 in range(10):
        U=wd(p,E,j,t0,23)
        for m,v in enumerate(U):
            a[anchor,(),B,m].append(v)
        if B:
            U=wd(p,E,j,t0,18)
            for S,m,b,r in block.choices(B):
                key=anchor,b,r,int(bool(m))
                v=sum((-1)**s.bit_count()*U[m|s]for s in range(1<<len(B))if s&S==s)
                a[key].append(v)
    cols={}
    for key,Y in a.items():
        n=18 if key[1]else 23
        W=np.array(Y,object)
        # Equal d contact positions may be present twice at one label.
        assert len(W)%10==0
        W=W.reshape(10,-1,n+1).sum(1)
        assert np.min(abs(W[:,-1]))>d('1e-17')
        r=np.array(disc(W[:,:n].T,n),float)
        ena=np.asarray(abs(W[:,-1]),float)
        assert np.max(abs(r)/ena)<2.001
        cols[key]=(r,ena)
    return cols
def weights(E,src,N):
    vals=[(i,b,tuple(r))for i,b,r in json.loads((base/code(E)/'vals.json').read_bytes())]
    T,nu=old.assign(E,src,vals,N)
    # Same merged columns as sample.prepare, using the frozen ten-point U.
    tags={};direct={};oldcols={}
    h=sha256()
    for (_,p,early),a in T.items():
        h.update(a.tobytes())
        for j,(i,u)in enumerate(early):
            if (p,early,j)not in tags:tags[p,early,j]=coeffs(p,early,j)
            for key,(A,v)in tags[p,early,j].items():
                m=len(A)
                if key not in direct:direct[key]=np.zeros((m+1,len(vals)))
                direct[key][:-1]+=A@a
                direct[key][-1]+=v@abs(a)
                if not key[1]:
                    phi=old.moment(p,early,j,key[-1],grid(9),p+N.u)
                    if key not in oldcols:oldcols[key]=np.zeros((9,len(vals)))
                    oldcols[key]+=(phi*N.w)@a
    h1=sha256()
    dct=np.array(wave(9)[1],float)[:,::-1]
    for key,Y in oldcols.items():
        h1.update(Y.tobytes())
        D=direct[key]
        assert (abs(Y)<=1.000001*D[-1]).all()
        D[:9]-=dct@Y
    wd.cache_clear()
    return direct,dict(T=h.hexdigest(),nine=h1.hexdigest(),columns=len(vals),depth=len(T))
if __name__=='__main__':
    N=old.f.Nodes(10)
    for E,src in groups().items():
        if len(sys.argv)>1 and code(E)not in sys.argv[1:]:continue
        z,b=weights(E,src,N)
        print(code(E),b,len(z),flush=True)

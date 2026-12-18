"""Replay archived static bounds for the orthogonal proposal variation."""
from orbit_reject import here,verified,scan,one,calc,wave,np,iv,R,csv,hashlib
from counts import lower
SCOPE='3c38a98a1e803a2002d58e794125a72eddcaf61347667c9ae1288b6442ad99b1'
def cross(y):
    k=np.mgrid[0:13,0:13,0:13].reshape(3,-1)
    a=np.exp(2j*np.pi*(wave@k)/13)
    val=lambda z:(z@a).real
    mode=lambda z:z@a.conj().T/13**3
    Q=scan.force.K+1
    L4=lambda z:np.mean(val(z)**4)**.25
    f=mode(sum(val(y*(3j*u))**2 for u in wave.T))
    g=Q*y+mode(val(y)**3)/6
    m=y-.001*g
    unit=np.zeros_like(y);unit[61]=1
    b=np.stack([unit,f,mode(val(y)**2)],axis=1)
    strip=lambda z,w:z-w@np.linalg.lstsq(w,z,rcond=None)[0]
    norm=np.linalg.norm
    v=strip(Q**2*m,np.column_stack([b,y]))
    return np.array([norm(y)**2,L4(y),norm(g),L4(g),norm(strip(y,b)),norm(v),L4(v/norm(v)),norm(g)**2-norm(Q*m)**2])
def prices(j):
    with np.load(scan.here.parent/'gibbs_fix/fields_512.npz') as a:
        with (scan.here/'prices.csv').open() as f: rows=list(csv.reader(f))
        x,t=one(j,int(a['total'][j]),a['sha'][j],rows[j][1])
    p=np.vstack([calc(x[i:i+128]) for i in range(0,len(x),128)])
    c=np.vstack([cross(a) for a in x[:2]])
    assert np.isfinite(p).all()
    err=abs(c-p[:2]).max()
    assert err<1e-7
    u,v,w,h,m,s,q,d=p.T
    marks=(t<.000499-1e-9)&(u>1+1e-6)&(u<4.4-1e-6)&(v<3-1e-6)&(w<100-1e-6)&(h<140-1e-6)&(m>.95+1e-6)&(s>3000+1e-6)&(q<1.45-1e-6)&(d<1240-1e-6)
    digest=hashlib.sha256(np.asarray(marks,dtype='u1').tobytes()).hexdigest()
    print(j,int(marks.sum()),digest,err,flush=True)
    return int(marks.sum())
def main():
    assert __debug__ and hashlib.sha256((here/'reject_scope.md').read_bytes().replace(b'\r\n',b'\n')).hexdigest()==SCOPE
    verified.verify()
    scan.ctx['prepare']()
    k=sum(prices(j) for j in (33,34))
    n=2*scan.n
    s=R(k)/n
    low=0
    for i in range(1,1001):
        p=R(i)/1000
        if s>p and n*(s*iv.log(s/p)+(1-s)*iv.log((1-s)/(1-p)))>40:low=i
    print('N, hits, lower/1000',n,k,low,flush=True)
if __name__=='__main__':main()

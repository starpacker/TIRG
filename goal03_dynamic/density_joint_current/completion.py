"""Low completion and exact finite inner products for the stationary probe."""
from stationary_probe import *
import prefix
TARGET=[82500000,-51850370,-16882305,-11177892,9424282,-27539634,-8660706,7228191]
def extract():
    H,g,L,a,w,Z,P=prefix.prefix()
    M=ce.st.Matrix()
    assert H==M.cols
    J=[F()]+[F(sum(y for i,y in col if not i),c.B)for col in M]
    rows={}
    for i,h in enumerate(H[1:],1):
        r=eig(h);d=r-144
        def factor(k,e):return 1-d/(d+e*r/k) if d>0 else F()
        phi=factor(p.k0,p.ell0)
        psi=factor(p.k1,p.ell1)
        cx=F('1.35')
        z=Z.get(h,F())*w[i]*c.orbit(h)/c.mul(h)
        def head(k,e):return 2*((k+e)*r-144*k)*a[i]
        a0=[L[i]*phi,-L[i] if d<0 else F(),(L[i]+head(p.k0,p.ell0))*phi,J[i]*phi]
        Q=L[i]+cx*P[i]
        a1=[Q*psi,(Q+head(p.k1,p.ell1))*psi,J[i]*phi+cx*z]
        rows[h]=[u/(2*p.ell0*w[i]) for u in a0]+[u/(2*p.ell1*w[i]) for u in a1]
    return rows,M,dict(zip(H,L))
def alpha(params):
    a,v,l,t,s,v1,t1,s1=[F(i,p.GRID)for i in params]
    return [1-a,(1-a)*l,(1-a)*t,(1-a)*s,a,a*t1,a*s1]
def dot(x,y):return sum(u*v for u,v in zip(x,y))
def lo(probe,trial=None):
    rows,M,ip=extract()
    assert len(rows)==11592
    assert set(map(bytes.fromhex,probe['low']))<=set(rows)
    lam=alpha(TARGET)
    high={bytes.fromhex(t):int(v)for t,v in probe['low'].items()}
    grid=ce.st.r.grid
    def aim(h):
        return round(grid*(dot(lam,rows[h])+F(high.get(h,0),GRID*c.B)))
    if trial is None:
        rhs={h:[aim(h)]*2 for h in rows}
        trial=M.solve(rhs)
    assert set(rows)==set(trial) and all(type(u)==int for u in trial.values())
    vec=[0]*len(M.cols)
    for h,col in zip(M.cols[1:],M):
        v=trial[h]
        for i,y in col:
            vec[i]+=v*y
    rz=sum(ip[h]*x for h,x in trial.items())/grid
    assert rz==sum(F(v*g[h]*500**len(h),grid*c.B*ce.T*prod(c.q[i]for i in h))
                   for h,v in zip(M.cols,vec)if len(h)<=4)
    totals=[F()]*8
    for h,t in zip(M.cols[1:],vec[1:]):
        v=(F(t,grid)+F(high.get(h,0),GRID))/c.B
        w=weight(h)/eig(h)
        for j,z in enumerate(rows[h]+[v]):
            totals[j]+=w*z*v
    rates=ce.st.r.high(trial)
    lifts={str(i):str(sum(a for (k,n),a in rates.items()if n==i))for i in (6,7)}
    return dict(Rz=str(rz),series=list(map(str,totals)),raising=lifts),trial
trialpath=here/'zlow.json.gz'
out=here/'response.json'
def read():return json.loads(out.read_bytes())
if __name__=='__main__':
    x=load()
    write='--write'in sys.argv
    tr=None if write else{bytes.fromhex(t):a for t,a in json.loads(gzip.decompress(trialpath.read_bytes())).items()}
    comp,test=lo(x,tr)
    del x['low']
    x.update(completion=comp)
    if write:
        with trialpath.open('xb')as f:f.write(gzip.compress(json.dumps({k.hex():a for k,a in test.items()},separators=(',',':')).encode(),mtime=0))
        with out.open('x')as f:json.dump(x,f,indent=1);f.write('\n')
    assert read()==x
    print('Rz low',float(F(comp['Rz'])),'lifting',comp['raising'],'inner',list(map(float,map(F,comp['series']))))

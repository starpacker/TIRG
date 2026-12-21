"""Independent 15-bit inverse residual and unscaled, signed, frequency-by-frequency replay."""
from data import *
from decimal import Decimal as T,getcontext
getcontext().prec=65
def fd(a):
    a=F(a)
    return T(a.numerator)/a.denominator
def audit(w,b,save=False):
    receipt=read('density_hist_extend/checked')
    info=setting(w)
    words=wordlist(w)
    freq=json.loads((home.parent/'density_adjoint4/fixed.json').read_bytes())['hist']
    pts=[sum(i*i for i in p)for p in __import__('itertools').product(range(-3,4),repeat=3)if sum(i*i for i in p)<=9]
    assert len(pts)==123
    for h,(p,_,_)in zip(words,info,strict=True):
        assert int(p)==1487*len(h)+4500*sum(pts[i]for i in h)-72000
    assert all(info[:6051,0]<0) and all(info[6051:,0]>0)
    matrix=np.memmap(b/'mat',dtype='<i8',mode='r',shape=(7959,7959))
    assert sha256(matrix).hexdigest()==read('density_high/exact')['matrix_sha256']
    vals=[]
    targets=[]
    forms=read('density_hist_radius/357_forms')
    coeff=[10**12,*base.B0['point']]
    a0=[sum(i*v for i,v in zip(col,coeff))for col in zip(*forms['rhs'])]
    E=edges(w)
    tags=[*records(),('null','')]
    for c,t in tags:
        obj=receipt[c][t]if t else receipt[c]
        vec=np.frombuffer(gzip.decompress((home/(c+t+'.gz')).read_bytes()),'<i8')
        y=vec[:-7960].tolist()
        vals.append(vec[-7960:-1])
        sums=[0]*7959
        for i,j,r0 in struct.iter_unpack('<iiq',E):
            sums[j]+=r0*y[i]
        rhs=[T(p+D*q)/(P*D*D)for p,q in zip(a0,sums)]
        targets.append((obj,rhs))
    # Reconstruct Mx without using the producer's radix or exact_mv.
    N=1<<15
    tail=np.array(vals,dtype='i8').T.copy()
    parts=[]
    for _ in range(4):parts.append(tail%N);tail//=N
    parts.append(tail)
    assert abs(tail).max()<N
    errors=[T(0)]*len(tags);norms=errors.copy()
    for i in range(0,7959,192):
        block=matrix[i:i+192].copy()
        for j,row in enumerate(block):row[i+j+1:]=matrix[i+j+1:,i+j]
        products=np.zeros((len(block),len(tags)),dtype=object)
        for v in range(4):
            s=block%N if v<3 else block
            assert abs(s).max()<N
            for l,x in enumerate(parts):
                products+=(s@x).astype(object)*N**(v+l)
            if v<3:block//=N
        for j,(z,rhs)in enumerate(targets):
            for k0,h in enumerate(products[:,j].tolist(),i):
                r=T(h)/(P*10**18)
                norms[j]+=r*int(vals[j][k0])/10**18
                errors[j]+=(r-rhs[k0])**2
    out={}
    table=info.tolist()
    adj={}
    for j,(c,t) in enumerate(tags):
        obj,_=targets[j]
        err=errors[j].sqrt()
        assert err<T(obj['defect']) and abs(norms[j]-T(obj['quad']))<=T('1e-24')
        if t:
            center,r7,rr,f=target(w,c,t)
            f=f.tolist()
        else:f=[(0,0)]*len(info)
        v=np.frombuffer(gzip.decompress((home/(c+t+'.gz')).read_bytes()),'<i8')
        tau=T(int(v[-1]))/D
        direct=T(base.B0['raw'])
        sums=[T(0)]*3;paid=sums.copy();outer=sums.copy()
        for i,((p,z,e),y,(g,width))in enumerate(zip(table,v[:-7960].tolist(),f,strict=True)):
            if p not in adj:
                r=T(p)/500
                q=r+max(T(0),T(144)+r)*fd(alpha)*(p>0)
                adj[p]=q,abs(r).sqrt()
            q,r=adj[p]
            # y times the scaled incoming column equals S/d' times the unscaled column.
            S=q*T(y)/(D*r)
            z0=T(z)*r/Y
            direct+=S*(S+2*z0)/q
            ii=0 if p<0 else 1 if i<182109 else 2
            raw=abs(tau*g/FG-S)
            sums[ii]+=raw**2
            cost=raw+tau*width/FG
            paid[ii]+=cost**2
            outer[ii]+=(cost+2*T(abs(y))/(D*10**20))**2
        assert T('-1e-20')<=T(obj['direct'])-direct<T('1e-7')
        margins=[T(x)-h for x,h in zip(obj['known_squares'],sums)]
        print('coefficient and grid margins',list(map(float,margins)),flush=True)
        for lo,hi,val in zip(paid,outer,obj['known_squares'],strict=True):
            # Displayed squares use an upward unit of 1e-24; allow 1e-48 for the decimal audit.
            assert lo-T('1e-48')<=T(val)<=hi+T('1e-24')+T('1e-48')
        out[c+t]=dict(defect_no_grids=str(err),direct_center=str(direct),known_squares_center=list(map(str,sums)))
        print(c,t,err,direct,flush=True)
    path=home/'audit.json'
    if path.exists():assert out==json.loads(path.read_bytes())
    elif save:
        with path.open('x')as f:json.dump(out,f,indent=1);f.write('\n')
if __name__=='__main__':audit(*map(Path,sys.argv[1:3]),'--save'in sys.argv)

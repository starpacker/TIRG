"""Joint Hodge residual, scalar two-shell tail, and exact cell weights."""
from direct import *
def radial(r,p):
    t=sum(comb(p,i)*(2*r)**(p-i)*fac(p+i)*(p+i+1+r)for i in range(p+1))
    e=sum((r**j)/fac(j) for j in range(90))
    return F(ceil(t/e*10**32),10**32)
A=F(1,6)/q[d]**2;C=F(1,3)/(q[a]*q[d])
def rho(t):return A*t*t+C*t*(1-t)
mid=C/(2*(C-A))
assert 0<mid<1
@lru_cache(None)
def cost(r,N=24):
    cap=r*r*rho(mid)
    v=Counter()
    for i in range(N):
        u=max(F(i,N),min(F(i+1,N),mid))
        v0=rho(u)
        h0=F(isqrt((cap*10**8)//v0),10**4)
        assert h0**2*v0<=cap
        for j in (2,4):v[j]+=v0**j*radial(h0,j)/N
    return cap,sq(v[2]+sigma*sq(v[4]))
def area(t,L,R):
    if not t:return F(),F()
    def part(rate):
        return tuple(t/rate-(1-x)/rate**2 for x in expon(rate*t))
    A=part(L);B=part(R)
    return tuple((A[i]-B[1-i])/(R-L)for i in (0,1))
def report(path):
    old=load('density_phase_reverse/exact.json')
    hodge=load('density_phase_reverse/center.json')
    rows=load(path)['rows']
    L=q[c];R=q[a]+2*q[d]
    assert L<R
    t1,t2=F(old['F0']['norm']),F(old['G0']['norm'])
    v1,v2=F(hodge['F']['mu']),F(hodge['G']['mu'])
    part=Counter();cells=[]
    for i,row in enumerate(rows):
        A2,B2,A4=(F(row[k])for k in ('F','G','F4'))
        loss,j=min((a0*A2**2+s*A4**2,j)for j in range(20,70)for a0,s in [cost(F(j,4))])
        price=dict(Fbase=t1*B2,Gbase=t2*A2,center=v1*B2+v2*A2,ball=sq(tau2*(loss+B2**2/24)))
        w=area(h*(1-F(i,len(rows))),L,R)[1]-area(h*(1-F(i+1,len(rows))),L,R)[0]
        assert w>0
        for k,y in price.items():part[k]+=y*w
        cells.append(dict(radial=str(F(j,4)),weight=fmt(w),loss=fmt(loss),**{k:fmt(y)for k,y in price.items()}))
    k=kernels(L,R)[0][0]
    fee=sum(part.values())
    return dict(F0=fmt(t1),G0=fmt(t2),Fcenter=fmt(v1),Gcenter=fmt(v2),tau2=fmt(tau2),
      cells=cells,total=fmt(fee),price_micro=fmt(fee*10**6/(2*k)),per_h_micro=fmt(fee*10**6/h),
      micro_by={t:fmt(v*10**6/(2*k))for t,v in part.items()})
if __name__=='__main__':
    prior='--discarded' in sys.argv
    z=report('density_phase_reverse/first_rows.json' if prior else 'density_phase_force/checked.json')
    print({k:v for k,v in z.items()if k!='cells'})
    print(z['cells'][0])
    f=base/('joint.json'if prior else 'checked.json')
    if '--write'in sys.argv:
        with f.open('x',encoding='ascii')as fp:json.dump(z,fp,indent=2);fp.write('\n')
    else:assert z==json.loads(f.read_bytes())

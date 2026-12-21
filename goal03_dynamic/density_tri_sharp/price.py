"""Single-edge Ito with a common signed endpoint, and two reversed predictions."""
from edge import *
from static import v
static_row=load('density_tri_sharp/static')
s2,s4=map(F,(static_row['L2'],static_row['L4']))
spec=load('density_force_p/creator')
pad=F(load('density_round_three/spectra')['multiplier'])
def d16(k):
    x,y=(F(spec[k]['higher'][str(j)])*pad for j in (16,32))
    return root(root(x**16+sigma*y**16,8))
D16=list(map(d16,'adc'))
field16=[root(root(upper({tuple(8*int(n==i) for n in legs):F(1)}),8))for i in legs]
@cache
def doublefield(j,k):
    return root(upper({tuple(4*int(l in (j,k))for l in legs):F(1)}),8)
def drift4(t):
    # H_i contains at most one shifted leg.
    B=forward(t)
    damp,nu,integ=prices(t)
    def term(i):
        j,k=(i+1)%3,(i+2)%3
        return B[i][()]*doublefield(j,k)+sum(
            B[i][l,]*(root(fac(4)*nu[l]**4,8)*fieldL[8][m]+integ[l]*D16[l]*field16[m])
            for l,m in [(j,k),(k,j)])
    return sum(D8[i]*term(i)for i in legs)
def difference(t):
    # H_i - v_i Z_j Z_k expressed in x and V=U+Delta.
    a=[exp(qi*(h-t))[1]for qi in q]
    b=[exp(qi*t)[1]for qi in q]
    result=[]
    for i in legs:
        j,k=(i+1)%3,(i+2)%3
        result.append({
            ():a[i]*(W[i]-W[j]*rho[k]-W[k]*rho[j])-v[i]*b[j]*b[k],
            (j,):-a[i]*a[j]*W[k]-v[i]*b[k],
            (k,):-a[i]*a[k]*W[j]-v[i]*b[j],
            tuple(sorted((j,k))):-v[i]})
    return result
def residual(s,t):
    # Each coefficient is a sum of two (possibly oppositely signed)
    # exponentials, so bound each component separately at either endpoint.
    du=difference(s);dv=difference(t)
    H=[]
    for i in legs:
        row={}
        for S in du[i]:
            j,k=(i+1)%3,(i+2)%3
            l=sum(q[y]for y in (j,k)if y not in S)
            delta=abs(v[i])*(exp(l*s)[1]-exp(l*t)[0])
            row[S]=rnd(max(buffer(du[i][S]),buffer(dv[i][S]))+delta)
        H.append(row)
    return rnd(DU*rung(H,t))
def run(N=128):
    dt=h/N;plain=buffer(previous(3))
    x2=plain*P2
    forward2=x2;forward4=plain*root(upper({(2,2,2):F(1)}),4)
    M=x2*x2
    R=F()
    cost=Counter()
    rev=list(conditional(N))
    for i in range(1,N+1):
        t=i*dt
        h2,d,_,_,_=local(fixed(3),t)
        M+=dt*h2
        err=residual(t-dt,t)
        step=dt*min(d,err+s2)
        forward2+=step
        forward4+=dt*drift4(t)
        R+=step
        p,r=rev[i]
        predict=p*s2+r*s4
        a=root(M)+R
        cost['static']+=2*dt*predict
        cost['moving']+=2*dt*err*a
        cost['within']+=2*dt*min(d*a,predict+err*a)
    p,r=rev[-1]
    cross=forward2*p+forward4*r
    sensor=F(load('density_tri_variance/sensor')['upper'])
    answer=(M+cost['within']+3*cross)/4+sensor
    return dict(cells=N,one_martingale=out(M),one_cross={k:out(x)for k,x in cost.items()},
        forward2=out(forward2),forward4=out(forward4),reverse2=out(p),rev_error=out(r),
        pair=out(cross),sensor=out(sensor),M2=out(answer))
if __name__=='__main__':
    row=run()
    print(json.dumps(row,indent=1))
    path=folder/'checked.json'
    if '--write'in sys.argv:
        with path.open('x')as fp:json.dump(row,fp,indent=1);fp.write('\n')
    else:assert row==json.loads(path.read_bytes())

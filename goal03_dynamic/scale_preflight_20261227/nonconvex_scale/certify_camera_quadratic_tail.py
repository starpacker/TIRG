"""Rigorous camera energy Chernoff upper under true passive path via quadratic OU tilt.
Exact rational outward matrices and full partition. No finite-drive or central score claim."""
from certify_passive_path_density import F,K,N,T,ex,series,point,pos_interval,sqrtup
from certify_centered_weak_score_tail import centered_score,root
from math import factorial
from pathlib import Path
import json
# exact frozen detector variances (from original baseline, proper complex camera mode).
noise=list(map(F,['0.0007476619160650642','0.00043839161449976796','0.0002236587457687685']))
# outward account for native baseline variances, prior independent 3e-18 enclosure.
eps=F('3e-18')
def I(x):return (F(x),F(x))
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def neg(x):return (-x[1],-x[0])
def sub(x,y):return add(x,neg(y))
def mul(x,y):
    p=[a*b for a in x for b in y];return min(p),max(p)
def div(x,y):
    assert y[0]*y[1]>0
    r=(1/y[1],1/y[0]);return mul(x,r)
def grid(x,D=10**50):
    return (F(x[0].numerator*D//x[0].denominator,D),F(-(-x[1].numerator*D//x[1].denominator),D))
def det(A):
    # symmetric interval LDL elimination; pivot lower >0 certifies all members, including actual.
    C=[list(row)for row in A];D=I(1);pivs=[]
    for i in range(len(C)):
        p=C[i][i];assert p[0]>0,(i,float(p[0]));D=grid(mul(D,p));pivs.append(float(p[0]))
        for j in range(i+1,len(C)):
            for k in range(j,len(C)):
                C[k][j]=C[j][k]=grid(sub(C[j][k],div(mul(C[j][i],C[k][i]),p)))
    return D,min(pivs)
def u(q,b,s,x):
    # w² can have either sign; entire cosh/sinh power series in w².
    w=q*q-4*b;r=q-4*s
    a=sum(w**j*x**(2*j)/factorial(2*j)for j in range(25))
    z=sum(w**j*x**(2*j+1)/factorial(2*j+1)for j in range(25))
    # since |w| T²<4, these geometric series remainder bounds are safe.
    f=abs(w)*x*x;assert f<4
    ta=f**25/factorial(50)/(1-f/(51*52))
    tz=x*f**25/factorial(51)/(1-f/(52*53))
    A=(a-ta,a+ta);B=(z-tz,z+tz)
    return grid(add(A,mul(I(r),B))),grid(add(mul(I(w),B),mul(I(r),A)))
def matrices(q,b,s,nu):
    a,d=u(q,b,s,T);den=add(d,mul(I(q-4*s),a));assert den[0]>0
    ts=[T*j/4 for j in range(5)]
    Lt=[];St=[]
    for x in ts:
        l=[];z=[]
        for y in ts:
            a,_=u(q,b,s,min(x,y));bb,_=u(q,b,s,T-max(x,y))
            w=grid(div(mul(I(2),mul(a,bb)),den));v=grid(div(ex(-q*abs(x-y)),I(q)))
            if x==y:w=add(w,(nu-eps,nu+eps));v=add(v,(nu-eps,nu+eps))
            l.append(grid(w));z.append(grid(v))
        Lt.append(l);St.append(z)
    return St,Lt
def cert(E,sH,sW,t):
    m=F('2.974');a=m-1;sH=F(sH);sW=F(sW);t=F(t)
    V=sum(F(n)/(k+m)for k,n in K.items());Zlo=a*V/2-V*V/8
    aH=a/2-sH/12;cH=sH*sH/24;s=aH/2;cW=sW*sW/12+sW**3/72;w0=-a*N/2
    const=cH+T*(w0+cW)-Zlo
    pr=ex(const)[1];piv=[];rows=[]
    for k,n in sorted(K.items()):
        q=k+m;b=F(N,4)+a*(m+1+2*k)/4-sW/6-sW*sW/48
        ax,ay,tail=series(q,b,s);xl,xh=point(ax,T,tail);yl,yh=point(ay,T,tail)
        assert min(pos_interval(ax,T*j/64,T*(j+1)/64,tail)[0]for j in range(64))>0
        v=1-2*s/q;den=v*(xl if v>=0 else xh)-2*yh/q;assert den>0
        pr*=sqrtup(1/den)**n
        if k in [9,18,45]:
            nu=noise[[9,18,45].index(k)];S,L=matrices(q,b,s,nu)
            ds,ps=det(S);dl,pl=det([[grid(sub(S[i][j],mul(I(t),L[i][j])))for j in range(5)]for i in range(5)])
            assert ds[0]>0 and dl[0]>0
            r=ds[1]/dl[0];pr*=r
            rows.append(dict(K=k,det_ratio_upper=float(r),min_original_pivot=ps,min_mgf_pivot=pl))
    # split long negative exponent with exact Taylor range.
    h=t*E;n=int(h//50)+1;prob=pr*ex(-h/n)[1]**n
    prob=min(F(1),prob);fees={p:centered_score(p)**2*root(prob,p)**(p-2)for p in [4,8,16,32,64]}
    p=min(fees,key=fees.get)
    out=dict(E=E,sH=str(sH),sW=str(sW),t=str(t),probability_upper=float(prob),probability_upper_grid=str(grid(I(prob),10**100)[1]),score_tail_upper=float(fees[p]),score_tail_upper_grid=str(grid(I(fees[p]),10**100)[1]),best_p=p,camera_matrices=rows)
    return out
if __name__=='__main__':
    rows=[cert(140,'7.6','9.6','.825'),cert(180,'7.6','9.6','.825')]
    for r in rows:print(r,flush=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(dict(scope='strict true passive conditional camera energy Chernoff and actual weak score tail, unchanged original physics, not finite-g or central certificate',rows=rows),indent=2)+'\n')

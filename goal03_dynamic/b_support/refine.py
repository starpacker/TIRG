"""Use the physical direction posterior to limit the integrated DD difference.

The remaining stationary moment recursion enters by a positive linear inverse.
"""
from fee import *
from functools import cache
levels=read('b_support/modes')['powers']
def power(i,r):return F(levels[str(r)][i])
@cache
def posterior():
    # .388 * atanh(x)/x^7 >= 1 by a convex minorant in y=x^2.
    f=F('.388')
    def derivative(y):
        return f*sum((j-3)*y**(j-4)/(2*j+1) for j in range(72))
    l,r=0,10**8
    while l+1<r:
        t=(l+r)//2
        if derivative(F(t,10**8))<0:l=t
        else:r=t
    y=F(l,10**8)
    v=f*sum(y**(j-3)/(2*j+1) for j in range(72))
    assert v+min(-y*derivative(y),(1-y)*derivative(y))>1
    assert F(read('paired_caps/table')['V'][1])<=V
    return rt(f*h*V/2,8)
def both(barrier=False):
    m=81*h/2
    e=sum(m**k/factorial(k) for k in range(1,13))+2*m**13/factorial(13)
    for label,c,p in terms():
        if label=='DD':
            i,j=sorted(k for k in p if k<3)
            x=h*abs(81-2*(K[i]+3))/2
            sh=sum(x**(2*k)/factorial(2*k+1) for k in range(6))+2*x**12/factorial(13)
            delta=w[j]-w[i]/sh
            v=2*h*delta*posterior()*(F(64,153)+e*F(64,425))
            assert v<c
            if barrier:
                s=F(read("b_posterior/checked")["DD"][str(i)+str(j)])*2*h
                assert 0<s<v
                v=s
            c=v
        yield label,c,p
def coupling(i,t):
    # t = [E|D|^(8/3), E|X|^4, E|X|^6, E|X|^8] at a positive support point.
    # On the actual stationary moments, M [Y4,Y6,Y8] <= a + b E|D|^(8/3).
    u=K[i]+3
    A=[F(0)]*3
    B=A[:]
    M=[[F(u if j==k else -j-2 if k==j-1 else 0) for k in range(3)] for j in range(3)]
    A[0]=2*power(i,2)
    for j,p in enumerate([[3,3,2,0],[3,0,0,5],[3,0,0,1]]):
        h0=8-sum(p)
        z=rt(power(i,12)**h0*prod0(t,p),8)
        A[j]+=h0*z/8
        B[j]=3*z/(8*t[0])
        for l in range(3):M[j][l]-=p[l+1]*z/(8*t[l+1])
    # w M = (0,0,1)
    w0=-M[0][0]/M[1][0]
    w1=-(M[0][1]+w0*M[1][1])/M[2][1]
    z=M[0][2]+w0*M[1][2]+w1*M[2][2]
    assert min(w0,w1,z)>0
    inv=[1/z,w0/z,w1/z]
    def inner(x):return sum(a*b for a,b in zip(inv,x,strict=True))
    assert list(map(inner,zip(*M)))==[0,0,1]
    return inner(A),inner(B)
def prod0(t,p):
    v=F(1)
    for a,k in zip(t,p,strict=True):v*=a**k
    return v
def refine(params,barrier=False):
    point=list(map(F,params['point']))
    assert len(point)==15 and min(point)>0
    slopes=[F() for _ in range(9)]
    inter=F()
    for label,c,p in both(barrier):
        value=F(1)
        for i,q in p.items():value*=point[i]**q
        term=c*rt(value,24)
        for i,q in p.items():slopes[i]+=term*q/(24*point[i])
        inter+=term*(24-sum(p.values()))/24
    a=F(params['a'])
    assert F(1,4)<=a<=1
    stat=F()
    debits=[]
    for i in I:
        v=max(F(),slopes[i+3]-a*X[i])
        b,d=coupling(i,[point[k+i] for k in [0,9,12,3]])
        assert min(b,d)>0
        debt=a*D[i]-slopes[i]-v*d
        assert debt>=0,(i,float(debt))
        stat+=v*b
        debits.append(dict(h_intercept=out(b),h_slope=out(d),slack=out(debt,True)))
    flow=angle(F(params['k']),F(params['r']),slopes[6:])
    return dict(a=str(a),posterior=read("b_posterior/checked")["eta8_norm_upper"] if barrier else out(posterior()),check=debits,flow=out(flow),intercept=out(inter),
                field=out(stat),fee=out(inter+stat+flow))
if __name__=='__main__':
    use='--barrier' in sys.argv
    params=read('b_support/'+('motion_params' if use else 'joint_params'))
    print(json.dumps({k:refine(v,use) for k,v in params.items()},indent=1))

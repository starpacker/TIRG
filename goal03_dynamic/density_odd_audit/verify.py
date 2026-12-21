"""Read-only cross-check of lag.json. Two distinct tail formulae and root tests."""
from words import check,load,up,F,fac,prod
from math import isqrt

def root(x,m=2):
    assert x>=0 and m>=1
    S=10**36
    U=x*S**m
    if m==2:
        y=isqrt(int(U))
    else:
        l=0;r=1<<((int(U).bit_length()+m-1)//m)
        while l+1<r:
            k=(l+r)//2
            if k**m>U:r=k
            else:l=k
        y=l
    assert y**m<=U<(y+1)**m
    return F(y+(y**m!=U),S)

def negexp(x):
    assert 0<=x<100
    b=F(1)
    for i in range(180,0,-1):b=1+b*x/i
    return 1/b

def pair(a,b):
    return root(a+sig*root(b))

def tilted(D,i):
    # i is the exponent of the cutoff. No per-point optimization.
    d=max(D)
    t=F(97,100)/d
    w=prod(1-t*y for y in D)
    assert w>0
    inv=(1-t*d)/d
    def moment(p):
        return negexp(i)*fac(p)*inv/(w*t**(p+1))
    return i/t,pair(moment(2),moment(4))

def gradient(n):
    # Markov survival integral after clipping X at u=n^2.
    u=n*n
    def moment(p):
        return min(g[m]*fac(p)*fac(m-p-1)/(fac(m-1)*u**(m-p))
                   for m in range(p+1,33))
    return F(u),pair(moment(2),moment(4))

def costs(a):
    old=load('density_odd_center/lag')[a]
    c=load('density_odd_center/signed'+a)
    D=list(map(F,load('density_odd_center/lag'+a)['L'].values()))
    cen=F(c['rms'])
    # Moment transfer from independently checked rounded Wick mass.
    subtotal=[]
    for v in c['rows'].values():
        x=F(v['mass']); y=F(v['four'])
        assert y>(1+sig**2)*x**2
        subtotal.append(x+sig*root(y-x**2))
    assert cen+F(1,10**14)>root(2*sum(subtotal))
    # Use the re-transferred upper in this calculation.
    cen=max(cen,root(2*sum(subtotal)))
    # W fourth norm
    Dg=load('density_history_filter/moments')
    main=sum(root(2*sum(F(z['norm4_squared']) for z in row.values()))for row in Dg.values())/2
    plus=root(2*sum(F(z['four_sq'])for z in load('density_odd_center/center').values()))
    shift=root(2*sum(F(v['c'])**2/(F(k)+F('2.974'))for k,v in c['rows'].items()))
    W4=main+plus+shift*root(2+sig*root(F(20)),4)
    assert W4<=F(old['W4'])
    m=F(load('density_prefix/flux')['mean'])
    u=F(load('density_prefix_joint/checked')['energy_mean'])
    assert 0<m<u
    U4=root(F(tail['delta'])+m*(2*u-m),4)
    g4=F(load('density_hodge_second/first')['C']['L4'])+U4
    P=load('density_hodge_second/checked')['P']
    p4=F(P['L4'])
    def dv(tag):return root(2*sum(F(r[tag]['L4'])**2 for r in grad.values()))
    regular=(p4*dv('G')+g4*dv('P'))/500
    motion=F(load('density_odd_motion/checked')['full']['total'])
    pad=F(1,10**13)
    assert pad**2>8*(1+81*sig)*(m+F(P['gaussian2']))/10**32
    z0=regular+cen+motion+pad
    assert regular<=F(old['explicit'])and z0<=F(old['test'])+F(1,10**14)
    tau=min(root(F(tail['tau2'])),Q+F(P['L2']))
    outer=root(Q**2/3)
    assert outer<=F(old['A_outer'])
    # Check the displayed cut choices directly with the alternative tail bound.
    i=int(F(old['M_clip'])*F(97,100)/max(D))
    L,x=tilted(D,i)
    assert L<=F(old['M_clip'])<L+F(1,10**23)
    assert x<=F(old['M_tail'])
    n=isqrt(int(F(old['G_clip'])))
    H,y=gradient(n)
    assert H==F(old['G_clip'])
    # Independent Pareto-moment estimate for the original gradient cutoff.
    def face(p):
        return min(F(p**p*(m-p)**(m-p),m**m)*g[m]/H**(m-p)
                   for m in range(p,33))
    assert pair(face(2),face(4))<=F(old['G_tail'])
    # Verify strict separation at upstream W2, even using the looser survival integral.
    def test(b,R,S):
        return z0+tau*root(R[0]+R[1]*(W4/b)**2)+Q*root(S[0]+S[1]*(W4/b)**2)/500
    oldb=F(old['W2'])
    target=F(old['A_upper'])
    B=F(load('density_tri_velocity/tight')['lower'])
    assert test(oldb,(L,x),(H,y))<oldb
    assert B>target
    # An independent bound using a root instead of one iteration.
    mats=[tilted(D,i)for i in range(18,55)]
    grads=[gradient(n)for n in range(46,78)]
    def opt(b,A):return min(A,key=lambda t:t[0]+t[1]*(W4/b)**2)
    l=z0;r=oldb
    for _ in range(28):
        t=(l+r)/2
        if test(t,opt(t,mats),opt(t,grads))<=t:r=t
        else:l=t
    U,V=opt(r,mats),opt(r,grads)
    assert test(r,U,V)<=r
    assert (r+outer)**2<=target
    return {k:up(v)for k,v in dict(W4=W4,explicit=regular,test=z0,
      original_M_tail_alt=x,original_G_tail_alt=y,original_test_rhs=test(oldb,(L,x),(H,y)),
      original_W2=oldb,alt_cut_M=U[0],alt_M_tail=U[1],alt_cut_G=V[0],
      alt_G_tail=V[1],alt_W2=r,outer=outer,alt_A_upper=(r+outer)**2).items()}

tail=load('density_prefix/tail')
sig=F(tail['sigma'])
grad=load('density_gradient_cost/checked')
Q=F(load('density_hodge_product/checked')['Q'])
g={m:(2*sum(root(F(v['G']['moments'][str(2*m)]),m)for v in grad.values()))**m
       for m in range(2,33)}
if __name__=='__main__':
    out={k:costs(k)for k in ('0','1')}
    check(out,'checked')
    print(out)

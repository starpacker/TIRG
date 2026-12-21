"""Paired affine cameras. Only saved small forms enter the price."""
from charge import *
def square(A,a):return sum(x*y*z for x,row in zip(a,A)for y,z in zip(a,row))
def mat(arr):return [[F(x)for x in row]for row in arr]
def load():
    compact=read('density_shared_cam/compact')
    c0=read('density_extra_freq/forms')
    corr=read('density_fenchel/correction')
    MV=[[F(x,corr['grid'])for x in row[:5]]for row in corr['matrix'][:5]]
    exact=read('density_high/exact');floor=F(1,4096)-F(exact['row_max'],exact['denominator'])
    assert floor>F(1,8192)
    inv=rt(1/floor)
    err=[F(t)for t in corr['residuals'][:5]]
    y=read('density_mark_center/camera_answer')
    y2=rt(F(sum(z*z for z in y),10**36))
    Y=[F(sum(z*r for z,r in zip(y,u)),10**30*(1<<40)) for u in c0['rhs']]
    EY=[y2*eps+F(sum(abs(z)*r for z,r in zip(y,u)),10**30*(1<<40))for u,eps in zip(c0['width'],err)]
    A0=mat(c0['matrix'])
    V0=mat(compact['direct']);Q0=mat(compact['Q']);Gap=mat(compact['gap'])
    return A0,MV,err,inv,V0,Q0,Gap,Y,EY
A,M,eps,inv,V,Qm,Gap,Y,EY=load()
# camera proxy coeff lift
def lift(v,t,s):
    u=t*ell1/ell0
    return [-u,v+F('2.88')*2*(k0*u-k1*t),0,u,s]
def camera(v,t,s):
    a=[F(1),v,t,s]
    b=lift(v,t,s)
    z=1+t
    quad=square(M,b)+z*z*F(checked['quadratic'])+2*sum((z*y*x+abs(z*x)*e)for x,y,e in zip(b,Y,EY))
    er=inv*(abs(z)*F(checked['linear_residual'])+sum(abs(x)*e for x,e in zip(b,eps)))
    return (square(V,a)+(rt(quad)+er)**2+4*k1*square(Qm,a))/(4*k1*ell1)
def radius(v,l,t,s):
    a=[F(1),v,l,t,s]
    quad=square(M,a)
    er=inv*sum(abs(x)*e for x,e in zip(a,eps))
    return (square(A,a)+(rt(quad)+er)**2)/(4*k0*ell0)
def gap_low(l,t,s,v1,t1,s1):
    a=[F(1),l,t,s,v1,t1,s1]
    return square(Gap,a)
GRID=10**8
points={30:[13328275,-59446685,-6479374,-12784628,11385825,-37295796,-10924636,9781312],
        50:[17011429,-58891951,-6748668,-12641364,11222156,-36533357,-10744403,9584082],
        100:[23549171,-57933781,-7270078,-12395894,10942184,-35237921,-10438175,9248976],
        200:[32292566,-56698531,-8068763,-12084019,10587312,-33611686,-10053749,8828299]}
def evaluate(q,params,n=cost):
    assert all(type(u)==int for u in params)and len(params)==8
    theta,v,l,t,s,v1,t1,s1=[F(x,GRID)for x in params]
    assert F()<theta<=1 and F(q)>=0
    r0=radius(v,l,t,s)
    r1=camera(v1,t1,s1)
    gap0=gap_low(l,t,s,v1,t1,s1)
    assert gap0>=0
    rows=center_bounds(l,t)
    rows=[[(h,tuple(abs(1+t1)*v for v in a))for h,a in cell]for cell in rows]
    # Discount the compact gap in the first radius before linear mixing.
    val,d=eval_bound(rows,F(q),theta,list(map(F,n)),r0-theta*gap0,r1,p)
    return val,dict(params=params,R0=up(r0),R1=up(r1),compact_gap_display=up(gap0),**d)
def price(q,n=cost):
    # Pick any fixed candidate, then certify that point without floating operations.
    bills=[evaluate(q,x,n)for x in points.values()]
    return min(bills,key=lambda a:a[0])
def check():
    assert abs(radius(v,l,t,s)-C0)<F('1e-15')
    opt0=[-20229527,-6763115,5454883]
    n1=camera(*(F(x,GRID)for x in opt0))/p
    assert n1<F('1.683806')
    ans=dict(grid=GRID,camera_only=opt0,N_camera=up(n1),prices={})
    for i in Q:
        val,d=evaluate(i,points[i])
        assert val<F(read('density_shared_cam/checked')['prices'][str(i)]['total'])
        ans['prices'][str(i)]=d
    return ans
if __name__=='__main__':
    ans=check()
    print(json.dumps(ans,indent=1))
    path=root/'paired.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as g:json.dump(ans,g,indent=1);g.write('\n')
    else:assert ans==json.loads(path.read_bytes())

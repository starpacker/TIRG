"""Visible residual, shared between instant current and history. Time-adapted clipping."""
from weighted import *
from math import ceil,isqrt
T=F(2,125)
def fmt(x,n=24):
    s=10**n;z=ceil(x*s)
    return ('-'if z<0 else '')+str(abs(z)//s)+'.'+str(abs(z)%s).zfill(n)
def shell():
    X=read('density_history_shell/checked')
    C=read('density_hodge_product/checked')
    S=read('density_static_lift/checked')['A']
    V=F(X['L4'])
    x4=F(S['X4'])
    assert x4>V>0
    sig=F(read('density_mark_center/mass_checked')['sigma'])
    eight={}
    for k in 'PK':
        m,B,N=four.load(k)
        y=[ur(t)for t in four.fourth(B,N)]
        for j in range(3,9):
            y=four.transfer(B,y)
            if j==4:e=sum(t*t for t in y)
        w=e+sig*ur(sum(t*t for t in y))
        eight[k]=ur(ur(ur(w)))
    v=ur(x4*V)+ur(F(1,2))*eight['P']*eight['K']*ur(ur(F(1,3)))
    return dict(Z=fmt(ur(F(1,3))*F(C['Q'])),Q2=fmt(F(X['L2'])+ur(F(1,3))*F(C['PK'])),
                Q4=fmt(v),P4=fmt(F(S['OP4'])),P8=fmt(eight['P']),K8=fmt(eight['K']))
def one(cam,params,tag='density_hist_energy/checked',resolution=256):
    st=read('density_static_lift/checked')[cam]
    S,J,C,c=[F(st[k])for k in ('nonJ_rms','Jv','J2_lower','gradient_charge')]
    Z,L,V,p=[F(params[k])for k in ('Z','Q2','Q4','P4')]
    rows=read(tag)[cam]
    M,N=[F(rows[t]['matrix_rms']) for t in (('P','N') if 'P'in rows else ('plus','minus'))]
    width=resolution
    def current(z):
        x=S+z/2
        return min(2*J-C+c+x*x,(x/2+ur(J+x*x/4))**2)
    def price(d,x):
        # For any k>=8, level t uses k*t^(-1/3).
        a=d*ur(T/2)
        b=M**2/(F('14.827')*x)
        k=8
        while k<100 and a*k*k*(k+1)**2 < b*(2*k+1):k+=1
        y=k*a+b/k**2
        pos=x*x/2+6*x*y/5+3*y*y/4
        neg=x*x/2+4*x*d/3+d*d
        return (pos+neg)/2,k,pos,neg
    opts=[]
    for j in range(9):
        w=F(j,8)
        x=F(fmt(ur(T*M/2)*(ur(N)+2*p+w*V)))
        def row(i):
            d=ur(Z**2*(1-F(i,width)))+(1-w)*L
            s=current(ur(Z**2*F(i+1,width)))
            h,k,plus,minus=price(d,x)
            return h+s,i,s,h,k,plus,minus
        fee,i,s,h,k,pos,neg=max(row(i)for i in range(width))
        opts.append(dict(alpha=str(w),total=fmt(fee),worst=i,cap=k,now=fmt(s),history=fmt(h),pos=fmt(pos),neg=fmt(neg)))
    a=min(opts,key=lambda d:F(d['total']))
    return dict(terms=opts,best=a,matrix=[fmt(M),fmt(N)],width=width,current_only=fmt(current(Z)))
def compute():
    s=shell()
    by={k:one(k,s)for k in 'AB'}
    return dict(norm=s,result=by)
if __name__=='__main__':
    d=compute()
    print(json.dumps(d,indent=1))
    if (dest/'joint.json').exists():assert d==read('density_history_shell/joint')

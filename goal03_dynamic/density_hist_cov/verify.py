"""Recheck the innovation envelope. Direct interval integration with integer squares."""
from budget import *
def verify(k):
    ref=load('density_hist_cov/joint')[k]
    params=all_inputs(k)
    assert ref['clips']==[16,12,10,8]
    S,P,N,T,x4,B=[params[j]for j in ('S','P','N','T','x4','B2')]
    a=root(T*P/4)*(root(N)+x4)
    x=F(load('density_hist_cov/orbit')['rms'])
    M=F(14827,1000)
    assert F(6)+8/F('.84')-(4-4/F('.84')**2)**2/4>=M
    I,J=ref['I'],ref['J']
    # Use a distinct 20-place fixed point and defer all /4^n denominators.
    unit=10**20
    bounds=[]
    for j,R in enumerate(ref['clips']):
        h=j+1
        coeff=[3*(h**4-j**4)*unit,16*(h**3-j**3)*ceil(unit*root(F(2))),48*(h**2-j**2)*unit]
        A,C,E=coeff
        V=[]
        for i in range(I):
            U=ceil(unit*a*(i+1)/I)
            d=ceil(unit*P/R*root((1-F(i,I)**4)/M))
            V.append((U,d))
        bounds.append((R,A,C,E,V))
    prices=[]
    for j in range(J):
        d2=B*(J-j)/J;d=root(d2)
        z=ceil(unit*root(T*d2/4))
        p=0
        for R,A,C,E,v in bounds:
            s=z*R
            p+=max(A*(t+s)**2+C*(t+s)*w+E*w*w for t,w in v)
        pos=F(p,3*256*unit**3)
        m=a*a+4*root(F(2))*a*d/3+d2
        if j==0:assert (pos+m)/2<=F(ref['history'])
        prices.append((S+(x+root(B*(j+1)/J))/2)**2+(pos+m)/2)
    assert max(prices)<=F(ref['four_JS_rate'])
    assert prices.index(max(prices))==ref['worst_cell']
    print(k,out(max(prices)),ref['four_JS_rate'])
if __name__=='__main__':
    for k in 'AB':verify(k)

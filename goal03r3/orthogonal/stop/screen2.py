"""Floating candidate support costs for the even posterior stop-loss."""
from screen import *
from math import sqrt,cosh,sinh
from scipy.special import ndtr
def rates(x,k,l,c):
    a=1+(x*x-c)/2
    K=k*np.exp(l)
    u,v=.5*(a+x),.5*(a-x)
    d=K*K-4*u*v
    h=np.sqrt(np.maximum(d,0.))
    left=np.log(2*v/(K+h))
    right=np.log((K+h)/(2*u))
    def T(j):
        r=ndtr((left-2*l*j)/np.sqrt(2*l))+ndtr((2*l*j-right)/np.sqrt(2*l))
        return np.where(d>0,r,1)*np.exp(l*j*j)
    z=term(x,k,l,c)
    y=np.exp(-2*l)*(u*T(2)+v*T(0)-K*T(1))
    t=np.exp(-2*l)*(u*T(0)+v*T(-2)-K*T(-1))
    return z,y+t,y-t
def envelope(l,k,c,ae,ad,center,N=.02305758472684):
    x=np.arange(0,4,.01)
    z,e,d=rates(x,k,l,c)
    v=z+ae*(e-center)**2+ad*d**2
    A=x[:,None]**(2*np.arange(5))
    y=np.array([1.,c,.007452,.004655,.00587])
    fp=linprog(y,A_ub=-A,b_ub=-v,bounds=[(0,None)]*5)
    axis=np.linspace(0,np.pi/2,40)
    qe=N*np.cos(axis)+.001375+sqrt(.01569**2*.007452/4+.00587/576)
    qo=N*np.sin(axis)+sqrt(.004655/36+.03138**2*.042764/4)
    prior=qe**2*(cosh(2*l)+1/(4*ae))+qo**2*(sinh(2*l)+1/(4*ad))
    late=qe**2*(cosh(.45)-cosh(2*l))+qo**2*(sinh(.45)-sinh(2*l))
    return fp.fun,prior,late,fp.x
def screen(l):
    tail=tailbase(l)
    options=[]
    for k in np.arange(1.,1.21,.02):
        for c in (.042764,.02,.0):
            select=[]
            for center in (.02,.04,.06):
                for ae,ad in [(.18,.1),(.18,.25),(.25,.2),(.25,.4),(.15,.15),(.4,.2)]:
                    x,y,w,b=envelope(l,k,c,ae,ad,center)
                    v=2*tail
                    z=x+y+(np.sqrt(v)+np.sqrt(w))**2
                    cost=k*4.69+sqrt(z.max())*23.49
                    select.append((cost,k,c,ae,ad,center,x,v,z.max(),b))
            options.append(min(select,key=lambda s:s[0]))
    print(l,tail,'min',min(options[::3],key=lambda s:s[0]),flush=True)
    i=3*min(range(len(options)//3),key=lambda i:options[3*i][0])
    print('components',[(t[2],t[0]) for t in options[i:i+3]],flush=True)
if __name__=='__main__':
    for l in [.04,.045,.05]:screen(l)

"""Numerical dual-candidate generator, not part of the proof."""
from screen2 import *
def search(l=.04,N=.023057585):
    tail=tailbase(l)
    phi=np.linspace(0,np.pi/2,401)
    A=N*np.cos(phi)+.001375+sqrt(.01569**2*.007452/4+.00587/576)
    B=N*np.sin(phi)+sqrt(.004655/36+.03138**2*.042764/4)
    x=np.linspace(0,1.45,601)
    U=x[:,None]**(2*np.arange(4))
    win=[]
    for k in [1.05,1.07,1.09,1.11]:
        for c in [.02,.03,.042764]:
            z,e,d=rates(x,k,l,c)
            for center in [.015,.025,.035,.05]:
                for a,b in [(.18,.15),(.21,.25),(.24,.36),(.3,.34),(.28,.5)]:
                    v=z+a*(e-center)**2+b*d**2
                    fit=linprog(m[:4],A_ub=-U,b_ub=-v,bounds=[(0,None)]*4)
                    p=fit.x
                    def objective(v2,L):
                        ca=cosh(2*l)+1/(4*a)+(1+1/L)*(cosh(.45)-cosh(2*l))
                        cb=sinh(2*l)+1/(4*b)+(1+1/L)*(sinh(.45)-sinh(2*l))
                        shift=(c-v2)/2
                        correction=(v2-m[1])*p[1]+shift*(center+ca*shift)
                        return fit.fun+(1+L)*2*tail+correction+(ca*A*A+cb*B*B).max()
                    cost,L=min((max(objective(v2,L) for v2 in (0,m[1])),L) for L in np.arange(.24,1.,.02))
                    result=4.69*k+23.49*sqrt(cost)
                    win.append((result,k,c,center,a,b,cost,L,p))
    print(l,tail,min(win,key=lambda z:z[0]),flush=True)
if __name__=='__main__':
    for l in [.04,.043,.046]:search(l)

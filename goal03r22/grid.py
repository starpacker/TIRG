"""Diagnostic grid, no conclusions from these maxima."""
from solver import *
def check():
    seed=int((home/'seed.txt').read_text().strip(),16)
    folder=dest/('tirg22_'+str(seed)[:18])
    X=np.load(home/'static.npy'); S=np.load(home/'sharp.npy'); ix=np.argsort(-np.load(home/'main.npz')['cap'])[[0,3,8,20,64,200,500,1000]];X=X[ix];S=S[ix]
    d=np.geomspace(.001,300,240)[:,None]
    r=np.geomspace(1/84,.336,71)[None,:]
    s=np.sqrt(r)*d
    m=np.minimum.reduce([.469+0*r,11.1*r,.35673*(1+2.026*r),.26422*(1+7.026*r),.19469*(1+17.026*r),.13623*(1+37.026*r),.07592*(1+97.026*r)])*d*d
    for t in [0,1]:
        V=values(X,t,S)
        w=solve(V,1,0,8)
        for index in range(0,8,2):
            g,H,j3,j4,E,n,R,D,G,Z,x,tt,M,T,L=V[index]
            P=np.maximum(M,T-.8*r)
            f=L-r-t*(.04058-(.04058*2.974-.04)*r)
            F=f+np.maximum(0,np.sqrt(np.maximum(0,P-L+r))-np.sqrt(.02487)*t)**2
            gam=1+3*s*s+6*s**4
            B=.05*(gam*E+(6+24*s*s)*s*s*n)+g*d+.05*(gam-1)*R*d+H*d*d+j3*d**3+j4*d**4+.0000273*d**5
            A=(x+np.minimum(.412*s,.101*d))**8
            print('t,z,D,x,box',t,Z,D,x,w[index],flush=True)
            for k in [1]:
                U=[s*s,m][k]
                force=.00585856*(D+G*d+.02*d*d+(Z/2+np.minimum(s,.258*d)/6)*U)**(8/3)
                neg=.05*gam*np.maximum(F*d*d+.005*U*U,(f-.066274*(1-2.974*r))*d*d+.025*U*U)
                y=B+A+force-neg
                ix=np.unravel_index(y.argmax(),y.shape)
                print('max,d,s,U,B,X,D,neg',*[round(float(x[ix]),6) for x in [y,d+0*r,s,U,B,A,force,neg]])
if __name__=='__main__':check()

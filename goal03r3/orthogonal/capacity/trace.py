"""Numerical comparison of saved capacity terms in the quartic estimator."""
from estimate import *
def price(V):
    X=V[:3];Y=V[3:]
    x=X.sum();y=Y.sum()
    p2=2*x*x+2*(X@X)
    b2=y*y+Y@Y
    pb=2*x*y-X@Y
    diag=(p2+2*pb+b2)/48
    var=(2*p2+16*pb+5*b2)/48
    base=diag+7*(x+y)**2/48
    for i in J:
        j,l=i-1,(i+1)%3
        t=X[i];s=Y[j]+Y[l];g=X[j]+X[l]+Y[i]
        non=((x+y)**2+g*g)/4
        add=(2*t*t+s*s+2*t*s)/4+(np.sqrt(X[j]*Y[l])+np.sqrt(X[l]*Y[j]))**2/2
        base+=(1/n[i]-1/12)*non
        var+=(1/n[i]-1/12)*add
    return base,var
def cost():
    W=np.array([vals(k) for k in range(1,5)])
    G=np.array([[one(i) for i in gaussian(k)] for k in range(1,5)])
    for v,p in list(costs())[-3:]:
        r,t=map(one,(v,p))
        c=np.array([comb(4,k)*r**(4-k) for k in range(1,5)])
        V=c@W
        total=sum(q*sum(price(row)) for q,row in zip(c,W))
        u=price(V)[0]
        s=c.sum()
        def opt(d):
            alpha=1+(1/d-1)/s
            beta=((1-d)*(s-1)+1/d-1)/s**2
            return alpha*total-beta*u
        fit=minimize_scalar(opt,bounds=(0,1),method='bounded')
        a=.85
        def bill(w):
            base=c@w
            price=lambda x:x*base+c@(w*L(a*base*x/w))
            ans=minimize_scalar(price,bounds=(0,1),method='bounded')
            return ans.fun,ans.x
        obs=np.array([bill(x)[0] for x in W.T[:3]]+[x/(2*(1-a)) for x in V[3:]])
        print('r, mass, V, original, revised, saved fourth, d, ζ',r,s,total,c@G[:,0],fit.fun,1-fit.fun/(c@G[:,0]),fit.x,*[bill(x)[1] for x in W.T[:3]])
        outlier=np.sqrt(t*sum(comb(4,m)*f for m,f in enumerate(G[:,1],1)))
        for ratio in (1,.75,.55):
            width=.000051+.00175*ratio
            eps=(np.sqrt(weighted(obs)+np.sqrt(outlier))+width)**2
            f=((fit.fun+outlier)**.25+width)**2
            l=(1+np.sqrt(2))*np.sqrt(f*f+eps*eps)/8
            print('width, HS, f, L',width,eps,f,l)
if __name__=='__main__':cost()

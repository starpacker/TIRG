"""Independent Fourier extraction of the two highest holomorphic coefficients."""
import joint as J
import top
import numpy as np
def compare():
    c=J.gaussian(np.random.default_rng(5001),3)
    s=J.gaussian(np.random.default_rng(7102),3)
    n=16
    theta=np.arange(n)*2*np.pi/n
    x=c[:,None,:]*np.cos(theta)[None,:,None]+s[:,None,:]*np.sin(theta)[None,:,None]
    x=x.reshape(123,-1)
    def coefficient(v,m):
        return np.mean(v.reshape(-1,n,3)*(np.exp(1j*m*theta)*2**(m/2))[None,:,None],axis=1)
    target=top.peak((c+1j*s)/np.sqrt(2),9,6)
    from diag import i,j,l
    result=np.zeros_like(target.T)
    A=J.prepare(x,4.5)
    for z,p in zip(*J.nodes(9)):
        a=J.h*z
        G,H=A(a)
        for u,r in zip(*J.nodes(6)):
            t=u*(J.h-a)
            B,D,M,var=J.coeff(J.h-a-t,t,4.5)
            # collect unrelated repeated Fourier coefficients via direct loop
            d1=np.zeros((123,x.shape[1]),complex)
            for k in range(3):
                for b in range(24):
                    y,v,w=i[k,b],j[k,b],l[k,b]
                    d1[y]+=D[k]*H[k,0,b]
                    d1[v]+=B[k]*G[k,0,b]*M[(k+1)%3]*x[w]
                    d1[w]+=B[k]*G[k,0,b]*M[(k-1)%3]*x[v]
            t0=J.moments(x,(G,H),a,t,4.5)[0]
            V=-np.expm1(-2*J.ft.q*t)/J.ft.q
            lin=np.sum(V[:,None]*np.abs(coefficient(d1/24,6))**2,axis=0)
            result+=2*p*r*(1-z)*np.stack([np.abs(coefficient(t0[0],7)[0])**2,np.abs(coefficient(t0[1],6)[0])**2+lin])
    print('circle holomorphic check max',abs(result.T-target).max())
    np.testing.assert_allclose(result.T,target,atol=1.e-13,rtol=1.e-12)
if __name__=='__main__':compare()

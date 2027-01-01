"""Three distinct reversals: exact angle quadratures and nonsymmetric endpoints."""
import numpy as np

def pair_moment(u,v,s,d,T):
    theta=2*np.pi*np.arange(96)/96
    # Rotate an arbitrary pair, possibly with unequal endpoint radii.
    xy=np.column_stack([w*np.exp(1j*theta) for w in ((u,v) if T==1 else (v,u))])
    Y=xy[:,0].real
    Z=(xy[:,1]*np.exp(-1j*s*d*np.pi/6)).real
    return np.array([Y,Z]).T

def check():
    for u,v in ((1.+.4j,-2.+1j),(.3+2j,.4-.8j),(1,1j)):
        det=np.imag(np.conj(u)*v)
        for s in (1,-1):
            for t in (1,-1):
                w=0.
                for d in (1,-1):
                    a=pair_moment(u,v,s,d,t)
                    b=pair_moment(u,v,-s,d,-t)
                    roll=int(np.argmin(np.abs(b[:,0]-a[0,1])+np.abs(b[:,1]-a[0,0])))
                    np.testing.assert_allclose(a[:,::-1],np.roll(b,-roll,axis=0),atol=2.e-14)
                    w+=2*d*np.mean(a[:,0]*a[:,1])
                np.testing.assert_allclose(w,s*t*det,atol=2.e-14)
            c=np.exp(1j*s*np.pi/6)
            m=2*(np.real(u)*np.real(v*np.conj(c))-np.real(u*np.conj(c))*np.real(v))
            np.testing.assert_allclose(m,s*det,atol=1.e-14)
    # For a stationary OU oscillator the complete scalar covariance is
    # exchangeable. Physical reversal instead changes the cross-covariance.
    C=lambda b:np.array([[1.16,np.exp(-.63)*np.cos(b*.9-np.pi/6)],
                         [np.exp(-.63)*np.cos(b*.9-np.pi/6),1.16]])
    np.testing.assert_array_equal(C(.9),C(.9)[::-1,::-1])
    assert not np.allclose(C(.9),C(-.9))
    print("PASS: physical reversal, label reversal, scalar exchange, unequal endpoint radii")

if __name__=="__main__":
    check()

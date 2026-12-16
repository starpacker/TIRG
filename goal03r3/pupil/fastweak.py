"""Same as weakdual.lensweak.major with contiguous real arrays for BLAS."""
from tilt import np,weak
tables=weak.tables
def series(x,h):
    i,j,k,C,Lin,z,D,Q=tables()
    x,h=np.asarray(x),np.asarray(h)
    assert x.ndim==2 and x.shape==h.shape and x.shape[1]==123
    xx=x[:,i]*x[:,j]
    hx=h[:,i]*x[:,j]+h[:,j]*x[:,i]
    hh=h[:,i]*h[:,j]
    def mat(a,b):return np.ascontiguousarray(a.real)@b+1j*(np.ascontiguousarray(a.imag)@b)
    u=np.stack((mat(xx*x[:,k],C)+x[:,61,None]*Lin,
        mat(hx*x[:,k]+xx*h[:,k],C)+h[:,61,None]*Lin,
        mat(hh*x[:,k]+hx*h[:,k],C),mat(hh*h[:,k],C)),2)
    d=np.stack((mat(x*x[:,::-1]-1/Q,D),mat(2*h*x[:,::-1],D),mat(h*h[:,::-1],D)),2)
    def mul(a,b):
        out=np.zeros((*a.shape[:-1],a.shape[-1]+b.shape[-1]-1),complex)
        for i in range(a.shape[-1]):out[:,:,i:i+b.shape[-1]]+=a[:,:,i,None]*b
        return out
    u2=mul(u,u)
    e=mul(u2,u2)/24
    e[:,:,:7]+=u2*(.5-.25*z[:,None])
    e[:,:,:3]+=d
    e[:,:,0]+=-.5*z+.125*z*z
    o=np.zeros_like(e)
    o[:,:,:10]=mul(u,u2)/6
    o[:,:,:4]+=u*(1-z[:,None]/2)
    return np.stack((e,o),1)
def major(x,h):return abs(series(x,h)).max(2)

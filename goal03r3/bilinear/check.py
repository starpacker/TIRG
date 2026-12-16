"""Independent derivative check, deterministic arguments only."""
from pilot import *
def check():
    rng=np.arange(1,62)
    def fixed(t):
        s=np.arange(1,9)[:,None]*rng
        z=np.sin(t*s)+1j*np.cos(.51*t*s)
        return np.column_stack([z,np.sin(np.arange(1,9)*t),z[:,::-1].conj()])/np.sqrt(q)
    x,y,z=map(fixed,[.77,.72,.17])
    t,op=force.prepare()
    z[:,~force.vis]=0
    _,_,_,gy,_,fy,_,y2=op(y,x,True)
    A,B=reverse(y,gy,fy,y2,x)
    for sig in [1,-1]:
        def calc(y):
            _,_,_,g,_,f,_=op(y,x)
            return sig*inner(x-y+h*g,f)-h*inner(f,f)/2
        vals=sum(c*(calc(y+j*z)-calc(y-j*z)) for j,c in [(1,45),(2,-9),(3,1)])/60
        err=abs(vals-inner(sig*A+B,z)).max()
        print('reverse derivative',sig,err)
        assert err<1e-11
    delta=(poly(y[:,ix])-poly(x[:,ix]))-diff(x[:,ix],y[:,ix],(y-x)[:,ix])
    print('harmonic increment',abs(delta).max())
    assert abs(delta).max()<1e-12
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(op.library._handle)
    t.cleanup()
if __name__=='__main__':check()

"""Check the zero-mode score using the exact Gaussian density ratio and FFT."""
from center import build,np,K,st

def literal(x,y):
    h=st.h
    _,U,G,_,_=st.action(x)
    _,V,H,_,_=st.action(y)
    q=K+1.6
    f=st.norm(y-x+h*G)
    r=st.norm(x-y+h*H)
    amp=U-V+st.dot((1+K)*(x-y),x+y)/2+(f-r)/(4*h)
    lp=(st.norm(y-x+h*q*x)-f)/(4*h)
    return np.column_stack([.3*st.norm(x)-U,U,lp,h*st.norm(q*x-G)/2,f,
                            x[:,61].real,G[:,61].real,amp])

def test():
    # Fully deterministic arguments, not generated with a transition rule.
    i=np.arange(1,25)[:,None]
    j=np.arange(1,62)
    def field(t):
        c=np.sin(j*i*t)+1j*np.cos((i+.1)*j*(t-.21))
        return np.ascontiguousarray(
            np.column_stack([c,np.sin(i*t),c[:,::-1].conj()])/np.sqrt(K+1.6))
    x,y=field(1.4),field(.81)
    cleanup,call=build()
    try:
        a=call(x,y)
    finally:
        cleanup()
    b=literal(x,y)
    # As a polynomial in y0 the exact log ratio has degree <=6.
    # A 7-node central stencil therefore recovers its exact derivative.
    v=np.zeros_like(y)
    v[:,61]=.5
    der=sum(c*(literal(x,y+j*v)[:,-1]-literal(x,y-j*v)[:,-1])
            for j,c in [(1,45),(2,-9),(3,1)])/30
    delta=abs(a-np.column_stack([b,der])).max(0)
    print('direct FFT discrepancies',delta)
    assert delta.max()<1e-10
    assert a[:,7].min()<0<a[:,7].max()

if __name__=='__main__':
    test()

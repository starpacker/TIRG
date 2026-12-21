"""Test equal-time marked slots in a deterministic real Fourier field over all 48 rotations."""
from equal import *
c=t.c
def run():
    X=np.array([(i*19%31-15+1j*(i*13%23-11))/54 for i in range(123)])
    X[c.Z]=.475
    X[62:]=X[:61][::-1].conjugate()
    Z0=X.copy()
    Z0[61]+=.824
    p=np.asarray(c.X)
    index=tuple(p.T)
    def field(x):
        F0=np.zeros((19,)*3,complex)
        F0[index]=x
        y=np.fft.ifftn(F0,norm='forward')
        assert np.max(abs(y.imag))<1e-12
        return y.real
    # All modes of the cubic fit in [-9,9]^3.
    active=.02*sum(field(3j*j*Z0)**2 for j in p.T)
    D0=1.974*X+np.fft.fftn(active-field(Z0)**3/6,norm='forward')[index]
    D0[61]-=.824
    G=np.array([list(H[:123]) for H in c.trans]).T
    D=D0[G]
    Y=X[G]
    @cache
    def wick(U):
        if not U:return np.ones(48)
        a=U[0]
        R=U[1:]
        n=R.count(122-a)
        y=Y[a]*wick(R)
        if n:y=y-n*(500/c.q[a])*wick(R.replace(bytes([122-a]),b'',1))
        return y
    def direct(H,a):
        R=H.replace(bytes([a]),b'',1)
        d=R.count(122-a)
        q0=c.q[a]/500
        # Integrate by parts at the marked slot BEFORE Wick creation.
        charge=2*q0*Y[a]*wick(R)
        if d:charge-=2*d*wick(R.replace(bytes([122-a]),b'',1))
        return charge
    terms=t.base()
    gaps=[]
    repeated=0
    for flag in [False,True]:
        A=t.directions(terms,flag)
        by=0.
        other=0.
        for H,(C,P,marks)in terms.items():
            c0=float(C[0]+flag*P[0])
            val=sum(D[i]*wick(H[:j]+H[j+1:])for j,i in enumerate(H))*500/c.rate(H)
            y=c0*val
            for a,x in marks.items():
                z=H.replace(bytes([a]),b'',1)
                if 122-a in z and not flag:repeated+=1
                # Replace the created Wick product by the same stationary control.
                error=direct(H,a)-2*(c.q[a]/500)*wick(H)
                assert abs(error).max()<1e-13
                y+=float(x[0])*(error-D[a]*wick(z))
            by+=y.mean()
        for U,s in A.items():
            for v,w in s.items():
                other+=float(w[0])*(D[v]*wick(U)).mean()
        gaps.append(float(abs(by-other)))
    assert repeated and max(gaps)<1e-10
    targets={}
    for u,t0 in A.items():
        for a in t0:
            d=u.count(122-a)
            crit=(min(2,d),int(61 in u))
            if crit not in targets or len(u)>len(targets[crit][0]):targets[crit]=(u,a)
    err=0.
    for u,a in targets.values():
        test=t.emit(u,a)
        defect=(D[a]*wick(u)).mean()
        charged=sum(j/c.B*wick(w).mean() for w,j in test.items())
        err=max(err,abs(defect-charged))
    assert err<1e-12
    return dict(marked_opposites=repeated,projection_abs=gaps,emission_cases=len(targets),emission_abs=float(err))
if __name__=='__main__':print(json.dumps(run(),indent=1))

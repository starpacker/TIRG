"""Symmetrized Gaussian price of the second vector and the constant part of the center."""
from anchor import *
def project(api,name,ranks):
    api.merged.argtypes=[ct.c_int,ct.c_void_p,ct.c_int,ct.c_int,ct.c_void_p,ct.c_double]
    stats=np.zeros((8,5))
    outer=np.zeros(8)
    row,curve,energy=hodge(name)
    for j,k in row.items():
        z,B,C,D=shrink(j,k)
        b=packet(B,C,D)
        orbit=c.orbit(bytes([j]))
        for d in ranks:
            u=np.zeros(5)
            rc=api.merged(j,b,len(b)//24,d,u.ctypes.data,float(c.S.lin))
            assert not rc,(j,d,rc)
            stats[d,:2]+=orbit*u[:2]
            stats[d,2:4]+=u[2:4]
            stats[d,4]=max(stats[d,4],u[4])
            outer[d]+=orbit*sum(sqrt(z[a,d])for a in [0,2,3])**2
    assert np.all(stats[:,0]<=outer+1e-6)
    return dict(norms=list(np.sqrt(stats[:,0])),total=float(np.sqrt(stats[:,0].sum())),g=list(stats[:,1]),
                raw=stats[:,3].tolist(),group=stats[:,2].tolist(),load=stats[:,4].tolist())
if __name__=='__main__':
    with compiled('symmetric.c')as api:
        print(json.dumps(project(api,sys.argv[1],range(2,int(sys.argv[2])+1))))

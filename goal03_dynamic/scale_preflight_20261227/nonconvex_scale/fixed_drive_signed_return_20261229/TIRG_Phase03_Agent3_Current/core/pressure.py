"""Generate pressure test space and Poisson trial. All bounds use pressure.cpp."""
import numpy as np
import sys
v = np.fromfile("divergence","u8,f8,f8")
l = np.fromfile("lo","u8,i4,i4,f8")
w = l["f0"]
t = np.r_[w[((w>=2**7)&(w<2**14)) | ((w>=2**21)&(w<2**28))],
          v["f0"][v["f0"]>=2**35]]
assert len(t)==792+1512
if sys.argv[1]=="prepare":
    t.tofile("extra")
else:
    from scipy.sparse import csc_matrix
    from scipy.sparse.linalg import gmres
    assert sys.argv[1]=="trial"
    e = np.fromfile("EL","u8,i8,i4,i4")
    ix = t.argsort()
    row = ix[np.minimum(t[ix].searchsorted(e["f0"]),len(t)-1)]
    ok = t[row]==e["f0"]
    A = csc_matrix((-e["f1"][ok].astype(float)/3e14,
                    (row[ok],e["f2"][ok])),shape=(len(t),len(t)))
    pos = {int(k):i for i,k in enumerate(t)}
    r = np.zeros(len(t))
    for k,c1,c2 in v:
        if k: r[pos[int(k)]]=(c1+c2)/2
    phi,rc = gmres(A,r,rtol=1e-13)
    assert rc==0
    phi.tofile("phi")

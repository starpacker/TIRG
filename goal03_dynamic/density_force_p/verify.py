"""Independent scalar Hermite powers and the fixed-output receipts."""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from creator import *
import fockbound,center
from math import comb,factorial
def check():
    # With rank one real tensors all inequalities for the real component are equalities.
    x=[0.,.1,.7,.4,.08]
    E=[2*t*t*factorial(j)for j,t in enumerate(x)]
    tab=fockbound.bounds(E,limit=24)
    v=np.ones(1)
    for l in range(1,13):
        v=np.polynomial.hermite_e.hermemul(v,x)
        h=sum(t*t*factorial(j)for j,t in enumerate(v))
        q=(h*4**l/comb(2*l,l))**(1./(2*l))
        np.testing.assert_allclose(q,tab[2*l],rtol=3.e-12)
    for g in f.root:
        var,R=amplitudes(g)
        E=2*var*np.array([1,1,2,6])
        b=fockbound.bounds(E,{(2,1):R[2],(3,1):R[3]})
        for t,v in b.items():np.testing.assert_allclose(v,fockbound.drift(g,t),rtol=1.e-10)
    c=read(herep/'center.json')
    for k,d in c.items():
        from ast import literal_eval
        F=literal_eval(k)
        e,A=center.inner(F)
        for t,v in fockbound.bounds(e,A,24).items():np.testing.assert_allclose(v,d['moments'][str(t)],rtol=2.e-9)
    receipt=read(herep/'apply.json')
    for group in receipt.values():
        for c in ('best','all'):
            np.testing.assert_allclose(fees(group[c]['matrix'])['fees'],group[c]['fees'],rtol=1.e-11)
    print(receipt['combined']['all']['total'])
if __name__=='__main__':
    check()
    if '--full'in sys.argv:
        subprocess.run([sys.executable,'-B','-X','utf8',str(herep/'apply_p.py')],check=True)
    print('OK')

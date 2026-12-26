"""Check the actual transform tables, then compare with Cartesian FFT values."""
from probe import *
from fractions import Fraction as F
from math import factorial
from itertools import product
import space
def constants():
    # Independent trigonometric enclosures using Machin and Taylor.
    pi=F('3.14159265358979323846264338327950288419716939937510')
    rt=F('1.41421356237309504880168872420969807856967187537694')
    def atan(x):
        return sum(F((-1)**k,(2*k+1)*x**(2*k+1))for k in range(64))
    assert abs(16*atan(5)-4*atan(239)-pi)+F(20,5**129)<F('1e-48')
    assert abs(rt*rt-2)<F('1e-48')
    tr={}
    for j in range(-6,7):
        x=2*pi*j/13
        assert abs(x)<3 and 2*F(3**64,factorial(64))<F('1e-48')
        for s in (0,1):
            a=rt*sum((-1)**(k//2)*x**k/factorial(k) for k in range(s,64,2))
            tr[j,s]=F(round(a*10**40),10**40)
    def basis(j,s):
        return tr[(int(j)+6)%13-6,int(s)]
    def err(a,b):
        return abs(F.from_float(float(a))-b)+F('1e-39')
    arrays=space.make()
    tab=table(0)
    assert tab.startswith(b''.join(x.tobytes()for x in arrays.values()))
    ref=np.frombuffer(tab[-6*2197*8:],dtype='<f8').reshape(6,2197)
    ax=max(err(arrays['axis'][i,j],basis(i*abs(k),k<0)if k else F(1))
           for j,k in enumerate(space.g)for i in range(13))
    re=max(err(value,basis(j,i>=62))for row,i in zip(ref,arm)
           for value,j in zip(row,space.p@space.k[i-61 if i>=62 else i]))
    counts=np.zeros(2197,dtype=int)
    rv=F()
    for i,(ix,co) in enumerate(zip(arrays['ri'],arrays['rv'])):
        k=space.k[i-61 if i>=62 else i]
        d=int(np.count_nonzero(k))
        scale=[F(1),F(1),rt/2,F(1,2)][d]
        expected={}
        for a in product(*[([abs(h),-abs(h)] if h else [0])for h in k]):
            sign=1
            f=0
            for w,h in zip(a,k):
                if w<0:
                    f+=1
                    if h<0:sign=-sign
            if f%2==int(i>=62):
                expected[int(space.index3(a))]=scale*sign*((-1)**(f//2))
        for j,b in zip(ix,co):
            if b==0:continue
            counts[j]+=1
            rv=max(rv,err(b,expected.pop(int(j))))
        assert not expected
    assert ax<F('1e-14') and re<F('1e-14') and rv<F('1e-15') and max(counts)<=4
    return dict(axis_error=float(ax),reference_error=float(re),rv_error=float(rv),occupancy=int(max(counts)))

def guarded():
    d,clean=gcc(here/'guard.c')
    tab=table(0)
    d.guard_batch.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_double,ct.c_void_p]
    d.guard_batch.restype=None
    try:
        z=static(0)[0][:512].copy()
        z[:,0]=np.clip(z[:,0],-7.8,6.17)
        z[:7,1:]=0
        for j,i in enumerate(arm):
            z[j+1,i]=9.99
        z[7:12,arm]=0
        z[12:15,0]=[0.,-.824,-1.648]
        z[15:18,1:]=0.
        z[15:18,1:62]=9.99/np.sqrt(61)
        z[15:18,0]=[-7.8,-.824,6.17]
        z[18:24,1:]*=9.99/np.linalg.norm(z[18:24,1:],axis=1)[:,None]
        assert np.max(np.linalg.norm(z[:,1:],axis=1))<=10
        tau=.03
        r=np.array([0.,.000001,.1,.5,1.,2.,4.,8.5])
        out=np.empty((len(z),2+22*len(r)))
        d.guard_batch(tab,len(z),z.ctypes.data,len(r),r.ctypes.data,tau,out.ctypes.data)
        L,err=out[:,:2].T
        box=out[:,2:].reshape(len(z),len(r),2,11)
        cen,ref=physical(z,tau)
        assert np.all(abs(L-ref)<=err)
        assert np.all(box[:,0,0]<=cen) and np.all(box[:,0,1]>=cen)
        assert np.all(np.diff(box[:,:,0],axis=1)<=0)
        assert np.all(np.diff(box[:,:,1],axis=1)>=0)
        return dict(stress_states=24,screen_states=len(z)-24,
                    med_guard=float(np.median(err[24:])),screen_max_guard=float(np.max(err[24:])),
                    largest_ratio=float(np.max(abs(L-ref)/err)))
    finally:clean()
if __name__=='__main__':
    result=dict(tables=constants(),point=guarded())
    print(json.dumps(result,indent=2))
    if '--write' in sys.argv:
        with (here/'guard.json').open('x',encoding='utf8')as a:
            json.dump(result,a,indent=2)
            a.write('\n')

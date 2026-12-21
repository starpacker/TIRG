from core import *
sys.path.insert(0,str(base.parent/'density_steady_exc'))
import jet
class Deriv(Engine):
    def __init__(self,arms=(0,)):
        self.d,self.clean=gcc(base/'score.c')
        self.d.score.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_double]
        self.d.score.restype=None
        self.tables={a:table(a)for a in arms}
        self.jets={a:jet.table(a)for a in arms}
    def run(self,z,arm=0,threshold=0.):
        z=np.ascontiguousarray(z,dtype='d')
        out=np.empty((len(z),18))
        assert z.shape==(len(z),123)
        self.d.score(self.tables[arm],self.jets[arm],len(z),z.ctypes.data,out.ctypes.data,threshold)
        return out
def diff(d):
    d.d.single.argtypes=[ct.c_void_p]*3
    d.d.single.restype=None
    for sc in [1,1.3,2.6]:
        z=np.random.default_rng(1234).standard_normal(123)*sc/np.sqrt(q)
        y=np.empty_like(z)
        d.d.single(d.tables[0],z.ctypes.data,y.ctypes.data)
        a=d.run(z+np.r_[np.eye(123),-np.eye(123)]*.00002/np.sqrt(q),threshold=1e20)
        g=(a[:123,0]-a[123:,0])/.00004
        print(np.linalg.norm(g-y),np.linalg.norm(g))
        assert np.linalg.norm(g-y)<1.e-7
if __name__=='__main__':
    d=Deriv()
    diff(d)
    d.clean()

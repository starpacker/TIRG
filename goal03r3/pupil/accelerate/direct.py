"""Optional caller-owned output. Identical kernels to gpujet with GPU transpose."""
if __package__:
    from .gpujet import *
else:
    from gpujet import *
_copy_source=r"""
extern "C" __global__ void scatter(const double2* in, double2* out, int width, int n) {
    __shared__ double2 s[32][33];
    int col=threadIdx.x, row=threadIdx.y;
    int base=blockIdx.x*32;
    #pragma unroll
    for(int k=0;k<32;k+=8) {
        if(base+row+k<width) s[row+k][col]=in[(base+row+k)*32+col];
    }
    __syncthreads();
    #pragma unroll
    for(int k=0;k<32;k+=8) {
        if(base+col<width && row+k<n) out[(row+k)*width+base+col]=s[col][row+k];
    }
}
"""
class Direct(Jet):
    def __init__(self,env):
        super().__init__(env)
        self.scatter=cp.RawKernel(_copy_source,'scatter')
        self.width=self.out.shape[0]
        with cp.cuda.using_allocator(self.alloc.malloc):
            self.trans=cp.empty((32,self.width),dtype=cp.complex128)
    def _into(self,x,v,dest):
        n=len(x)
        self.input[:,0,:n]=x.T
        self.input[:,1,:n]=v.T
        self.data.set(self.input)
        vec,ak=self.data,self.a
        f,sh,ll,pair,cuts,ix,ptr,tab,sel=self.info
        sq,F,G,D,m,p,y,cx,ys,ds,H,cy,J,xx,yy,mm,ff=self.buf
        npair,nrow=self.env.p,self.env.n
        def launch(name,rows,*args):
            self.K[name](((rows+3)//4,),(128,),args)
        launch('xs',925,vec,tab,ptr,sq,F)
        launch('gx',124,vec,sq,F,ll,f,ak,G,D,m,p,y,cx)
        launch('ys',925,vec,y,tab,ptr,ys,ds)
        launch('hy',123,y,ys,ll,f,H,cy)
        launch('jj',96,vec,y,H,ys,ds,ll,sel,J)
        launch('pairs',npair,vec,y,m,F,ak,pair,np.int32(npair),xx,yy,mm,ff)
        launch('orbit',4*nrow,xx,yy,mm,ff,ix,cuts,np.int32(nrow),self.pol)
        launch('moments',1045,vec,y,p,D,F,G,H,J,cx,cy,f,sel,sh,self.val)
        self.scatter(((self.width+31)//32,),(32,8),(self.out,self.trans,np.int32(self.width),np.int32(n)))
        self.trans[:n].get(out=dest)
    def into(self,x,v,buf):
        n=len(x)
        if x.shape!=v.shape or x.shape!=(n,248) or buf.shape!=(n,self.width) or n<=0:
            raise ValueError('shape mismatch')
        if not buf.flags.c_contiguous or not buf.flags.writeable or x.dtype!=v.dtype or x.dtype!=buf.dtype or x.dtype!=np.complex128:
            raise ValueError('use complex128 and a writable C-contiguous output')
        for i in range(0,n,32):
            self._into(x[i:i+32],v[i:i+32],buf[i:i+32])
        return unpack(buf)
    def jet(self,x,v):
        return self.into(x,v,np.empty((len(x),self.width),dtype=np.complex128))
def unpack(buf):
    n=len(buf)
    return buf[:,:1045].reshape(n,55,19),buf[:,1168:].reshape(n,-1,43),buf[:,1045:1168]
class Pupil(tilt.Pupil):
    def __init__(self,keep=210):
        super().__init__(keep)
        self.gpu=Direct(self)
    def jet(self,x,dx=None):
        return super().jet(x,dx) if dx is None else self.gpu.jet(x,dx)
def run(repeat=8):
    t0=time.perf_counter()
    env=Pupil()
    print('setup s',time.perf_counter()-t0,'MiB',env.gpu.alloc.total_bytes()/2**20,flush=True)
    rng=np.random.default_rng(15746815)
    tlist=[]
    tests=[32,4,60,128]+[32]*repeat
    buf=np.empty((max(tests),env.gpu.width),complex)
    count=0
    for step,n in enumerate(tests):
        x,v=tilt.draw(rng,n,'real' if step==0 else True)
        begin=time.perf_counter()
        result=env.gpu.into(x,v,buf[:n])
        end=time.perf_counter()
        expected=tilt.Pupil.jet(env,x,v)
        last=time.perf_counter()
        error=[np.max(abs(a-b)) for a,b in zip(result,expected)]
        # Arithmetic equivalence. A zero may have either sign.
        different=sum(np.count_nonzero(a!=b) for a,b in zip(result,expected))
        bits=sum(np.count_nonzero(a.view(np.uint64)!=b.view(np.uint64)) for a,b in zip(result,expected))
        print('N, GPU CPU ms/node, max abs, unequal, differing uint64',n,
              round((end-begin)*1e3/n,4),round((last-end)*1e3/n,4),
              float(max(error)),different,bits,flush=True)
        assert different==0 and all(np.isfinite(a).all() for a in result)
        count+=n
        if step>=4:tlist.append([(end-begin)*1e3/n,(last-end)*1e3/n])
    print('N',count,'items',count*env.gpu.width,'median',np.median(tlist,axis=0))
if __name__=='__main__':run(*map(int,sys.argv[1:]))


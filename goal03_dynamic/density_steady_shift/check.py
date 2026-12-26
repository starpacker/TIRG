"""Direct check of each zero power from the symmetric polynomials; deterministic inputs."""
from shift import *
import time,importlib.util
def spectrum(G):
    t=G.reshape(6,-1)
    return np.sum(np.linalg.eigvalsh(t@t.conj().T)**32)**(1/64)
def matrix(deg):
    D=np.zeros((3,3,123,123),float)
    for t,a in enumerate(t0[:3]):
        for i,j in product(range(123),repeat=2):
            k=idx.get(sub(sub(w[a],w[i]),w[j]))
            if k is None:continue
            D[:,t,i,j]=list(map(float,x3(a,i,j,k)))
    return D
def check():
    e=Engine()
    try:
        import screen
        spec=importlib.util.spec_from_file_location('drift_rows',here.parent/'density_replica/pilot.py')
        mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
        a=np.arange(123)
        z=np.array([[((i*j*47+2*j+13*i)%71-35)/42 for j in a]for i in range(5)])
        z[0]=0.
        z[:,0]=[-.824,1.3,-1.,0.,2.1]
        now=time.time()
        v=e.run(np.tile(z,[80,1]))[:len(z)]
        print('seconds per 400 diagnostic evaluations',time.time()-now,flush=True)
        true=mod.evalrow(z,mod.plans(0))[:,1:]
        observed=v[:,:,:,:6]
        vals=np.einsum('nmij,ni->nmj',observed,np.stack([z[:,0]**k for k in range(3)],axis=1))
        diff=np.max(abs(vals[:,:2].reshape(len(z),12)-true))
        print('old',diff)
        assert diff<1.e-10
        for t,k in enumerate(screen.axes):
            bias=np.zeros(len(z),complex)
            y=mod.modes(z)
            for h,_,p in screen.terms(k):
                if not p:continue
                term=y[:,[idx[j]for j in h]].prod(1)
                if len(h)==3:
                    for j in range(3):
                        l=tuple(-r for r in h[j])
                        if h[(j+1)%3]==l:term-=y[:,idx[h[(j+2)%3]]]/float(q[idx[l]])
                bias+=float(p)*math.factorial(len(h))/math.prod(math.factorial(d)for d in Counter(h).values())*term
            err=vals[:,2]-vals[:,1]
            d=max(np.max(abs(err[:,t]-np.sqrt(2)*bias.real)),np.max(abs(err[:,t+3]+np.sqrt(2)*bias.imag)))
            print('delta',k,d)
            assert d<1.e-10
        c=np.array(w)
        key=lambda a:((a[...,0]+10)*23+a[...,1]+10)*23+a[...,2]+10
        ix=np.full(23**3,123)
        ix[key(c)]=a
        p=ix[key(c[t0[:3],None]-c)]
        r=ix[key(c[t0[:3],None,None]-c[:,None]-c)]
        d3=matrix(3)
        d2=np.zeros((3,3,123))
        d1=np.zeros((3,3))
        for h,t in enumerate(t0[:3]):
            d1[:,h]=list(map(float,x1(t)))
            for j,i in enumerate(p[h]):
                if i<123:d2[:,h,j]=list(map(float,x2(t,j,i)))
        f=np.sqrt(np.array(Q,float))[1:]
        ham=[]
        for y,stream in zip(mod.modes(z),v):
            b=np.r_[y,0.];b[0]=0
            W=d2[:,:,1:]*2
            D3=3*d3[:,:,1:,:]
            x=W*b[p[:,1:]]+(D3*b[r[:,1:,:]])@b[:123]
            x+=d1[:,:,None]*(t0[:3]==a[1:,None]).T
            x1b=W*(p[:,1:]==0)+2*D3[:,:,:,0]*b[r[:,1:,0]]
            x2b=D3[:,:,:,0]*(r[:,1:,0]==0)
            for j,V in enumerate([x,x1b,x2b]):
                for s0,row in enumerate(V):
                    jx=row*f
                    J=np.r_[jx,jx[:,(a[:122]+61)%122].conj()]
                    ham.append(abs(stream[s0,j,6]-2e-6-spectrum(J)))
            H=D3[:,:,:,1:]*b[r[:,1:,1:]]+.5*W[:,:,:,None]*(p[:,1:,None]==a[1:])
            H1=D3[:,:,:,1:]*(r[:,1:,1:]==0)
            for j,V in enumerate([H,H1]):
                for s0,row in enumerate(V):
                    h0=row*f*f[:,None]
                    H2=np.r_[h0,np.roll(h0,(61,61),axis=(1,2)).conj()]
                    target=spectrum(H2) if j==0 else np.linalg.norm(H2.reshape(6,-1),axis=1).max()
                    ham.append(abs(stream[s0,j,7]-2e-6-target))
        print('J/H maximum deviation',len(ham),max(ham))
        assert max(ham)<5e-9
    finally:e.clean()
if __name__=='__main__':check()

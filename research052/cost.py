from full import *
def cost(X):
 N=len(X)
 F=fft((inv(1j*ks*X[:,None])**2).sum(1))
 mass=cp.asnumpy(masses(X,F)).reshape(N*2,2)-1e-10
 fail=mass.min(1)<=0
 mass[fail]=1.
 raw=cp.asnumpy(evaluate(X)).reshape(N*2,2,6)
 x=mx(abs(inv(X)))+4.8
 y=x+d*(mx(abs(inv(freq*X)))+4.8+11.1*x**3/6+.02*mx(abs(inv(F)))+16)+2
 G=lambda z:82*z+z**3/6
 err=cp.asnumpy(8*((x+y)**4/24+d/4*(G(x)**2+G(y)**2))*128.**(-6)/(1-1/128))
 e=cp.zeros_like(X);e[:,0,0,0]=1
 co=cp.stack([.02*F-2.28*e,1.68*e-fft(inv(X)**2)/2,-X/2,-e/6],axis=1)
 a=2.28/2.68*(1-.99732**host.arange(64))
 gram=cp.asnumpy(inv(co)).reshape(N,4,-1)
 gram=gram@gram.transpose(0,2,1)/gram.shape[-1]
 gram=host.repeat(gram,2,axis=0)
 np=host
 M,T=((raw@weights.T)+1e-10+np.repeat(err,2)[:,None,None]).transpose(1,0,2)
 s=np.tile([-1,1],N)[:,None]
 A=np.stack([s+0*a,s*a,s*0+a*a,s*a**3],axis=2)
 t2=.0005*np.sum((A@gram)*A,axis=2)
 chi=np.sqrt(np.expm1(t2))
 b=np.sqrt(np.expm1(t2)-t2+.0005*a**4*gram[:,2,2,None])
 z=mass.min(1)[:,None];l=mass[:,1,None]
 K=M*M/2+(z+M)*np.log1p(M/z)-M
 D=K+chi*M+T*np.log1p(M/z)
 V=M*M*(np.exp(2*np.sqrt(5*t2))+(1+np.minimum(T/l,chi/np.sqrt(l)))/z)
 C=K+b*np.sqrt(V)+D+2*V
 C[fail]=np.inf
 assert not np.isnan(C).any()
 return C.reshape(N,2,64).mean(1)
if __name__=='__main__':
 dev=cp.asarray(host.load(root/'research051/dev.npy'))
 ref=host.loadtxt(root/'research049/cost.csv',delimiter=',')
 t=time.time()
 out=host.concatenate([cost(x) for x in cp.split(dev,16)])
 print('seconds',time.time()-t,'diff',host.min(out-ref),host.max(out-ref))
 assert host.all(out>=ref-1e-14) and abs(out-ref).max()<1e-8
 print('mean',host.maximum.accumulate(out,axis=1).mean())

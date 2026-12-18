from probe import *
def improved():
    C={int(i):int(j)/1e36/64 for i,j in csv.reader((root/'research338/excess.csv').open())}
    re=8*(.000103678605638+.495e-6);ro=8*(.000220365286921+.955e-6)
    rho=.11729;eps=2.194e-10
    zz=np.linspace(0,1,4096)
    grid=np.arange(.5,2.06,.01)
    dc=np.amax((1-zz**48)[None,:]+grid[:,None]*np.mean(zz[None,:]**np.arange(48)[:,None],axis=0)[None,:],axis=1)
    U=dc/(rho+grid/48)
    V=dc*48/grid
    for g in (4.6,):
        M=[]
        cost=2*48**2*g*g*eps*rho/(1-rho)/dc
        for k in range(540,590,2):
            vec=np.exp(np.arange(48)*2*k/1e5)
            keys=list(C)
            h=C[k]
            gap=h*k/1e5+2*sum(C[i]*(j-i)/1e5 for i,j in zip(keys,keys[1:]) if i>=k)+20*C[4700]+1e-73
            for p in np.arange(1.01,1.23,.02):
                cc=vec[1:]
                pair=np.sqrt(2*np.arange(1,48)*gap)+(1-1/p)*np.sqrt(h)
                fees=2*g*g*(h/cc+cc*pair**2/(cc-1/p)**2)
                B=np.dot(cc,np.cumsum(fees))
                A=sum(vec)
                for beta in np.arange(.02,1/(p*max(vec)-1),.01):
                    w=np.mean(beta*vec**2/(1-beta*(p*vec-1)))
                    r2=re**2+ro**2/(1+beta)
                    for lam in (1.75,):
                        a=np.maximum(A+w*U,(A+w*V)/lam)
                        b=B+w*cost
                        value=(r2*a+b/a)*1e6
                        idx=value.argmin()
                        M.append((value[idx],k,round(p,2),round(beta,2),round(grid[idx],3),lam))
        for lam in (1.75,): print('dynamic',g,lam,*min(x for x in M if x[-1]==lam)[:-1])
if __name__=="__main__":improved()

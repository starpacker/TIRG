"""Static shared-visible Gaussian diagnostic. Never samples a dynamical step."""
from pathlib import Path
import sys,itertools,json
import numpy as np
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_mh_gate'))
from space import k,Q,angles,index3,N
m=2.974
b=.824
q=Q+m-1
K=Q-1
u=np.r_[k,-k[1:]]
v=np.arange(123)
pdict={tuple(i):j for j,i in enumerate(u)}
alpha=(.04*K/(2*q+m)).sum()
t=(1/q).sum()
center=.987*(b*b+t)+(alpha-m*b)*b-(b**4+6*b*b*t+3*t*t)/24
def triple():
    # include one of t and -t, with permutation multiplicity
    for i in v:
        for j in range(i,123):
            l=pdict.get(tuple(-u[i]-u[j]),-1)
            if l<j:continue
            if tuple(sorted((i,j,l)))>tuple(sorted(((i+60)%122+1 if i else 0,(j+60)%122+1 if j else 0,(l+60)%122+1 if l else 0))):continue
            s=K[i]+K[j]+K[l]
            g=.01*(m*s+(2*(K[i]*K[j]+K[i]*K[l]+K[j]*K[l])-K[i]**2-K[j]**2-K[l]**2))/(s+3*m)
            coef=1 if i==l else (3 if i==j or l==j else 6)
            yield i,j,l,g*coef*(2 if i else 1)/3
def pair(cam):
    seen=set(cam)
    for out in cam[:3]:
        for i in v:
            j=pdict.get(tuple(u[out]-u[i]),-1)
            if j<i or (i in seen and j in seen):continue
            w=1 if i==j else 2
            d=.01*(K[i]+K[j]-K[out])-.412
            r=.04*((K[i]-K[out])*q[i]+(K[j]-K[out])*q[j])/(q[out]+q[i]+q[j])
            yield out,i,j,w*d,w*(d-r)
def plans(arm=0):
    cam,hid=list(angles())[arm]
    tri=np.array(list(triple()))
    rows=np.array(list(pair(cam)))
    return cam,hid,tri,rows
def modes(z):
    f=(z[:,1:62]-1j*z[:,62:])/np.sqrt(2)
    return np.c_[z[:,0],f,f.conj()]
def realspace(y,indices):
    w=np.zeros((len(y),N),np.complex128)
    w[:,index3(u[indices])]=y[:,indices]
    return np.fft.ifftn(w.reshape(-1,13,13,13),axes=(1,2,3),norm='forward').real.reshape(-1,N)
def evalrow(z,plan):
    cam,hid,tri,rows=plan
    i,j,l=tri[:,:3].astype(int).T
    y=modes(z)
    xyz=realspace(y,v)
    vis=realspace(y,cam)
    w=(y[:,i]*y[:,j]*y[:,l]).real@tri[:,3]
    x0=z[:,0]+b
    pot=.987*((z*z).sum(1)+2*b*z[:,0]+b*b)+(alpha-m*b)*x0+w-((xyz+b)**4).mean(1)/24-center
    A=np.fft.fftn(((vis**3-xyz**3)/6).reshape(-1,13,13,13),axes=(1,2,3),norm='forward').reshape(-1,N)[:,index3(u[cam[:3]])]
    A+=y[:,cam[:3]]*(1/q[hid]).sum()/2
    ans=[]
    for n,c in enumerate([.425,.575]):
        X=A+c*y[:,cam[:3]]
        for a,t0 in enumerate(cam[:3]):
            r=rows[rows[:,0]==t0]
            i,j=r[:,1:3].astype(int).T
            X[:,a]+=(y[:,i]*y[:,j])@r[:,3+n]
        ans.append(np.c_[X.real,-X.imag]*np.sqrt(2))
    return np.column_stack([pot]+ans)
def samples(n=1024,r=32,arm=0):
    plan=plans(arm)
    g=np.random.default_rng(1121701+arm)
    obs=plan[0]
    rows=[]
    for i in range(n//(256//r)):
        z=g.normal(size=(256,123))/np.sqrt(q)
        z[:,obs]=np.repeat(z[::r,obs],r,axis=0)
        rows.append(evalrow(z,plan))
    return np.vstack(rows).reshape(n,r,13)
def kernel(rows):
    w=np.exp(rows[:,:,0])
    print('Z',w.mean(),w.std(),w.max(),rows[:,:,0].mean())
    costs=[]
    for h in range(2):
        a=rows[:,:,1+h*6:7+h*6]
        x=(a*a).sum(axis=2)**2
        print('second/fourth',np.sqrt(x).mean(),x.mean(),(w*np.sqrt(x)).mean()/w.mean(),(w*x).mean()/w.mean())
        d=np.maximum(0,x[:,:,None]+x[:,None,:]-2*(a@a.transpose(0,2,1))**2)
        print('predict',((a.transpose(0,2,1)@(a*w[:,:,None]))**2).sum((1,2)).mean()/len(a[0])**2)
        for l in [1,2,3,4,6,8,12,16,24,32,48]:
            f=w.mean(1)-np.sqrt(((w[:,:,None]*w[:,None,:])*np.exp(-d/l)).mean((1,2)))
            delta=-l*np.log(1-f.mean()/w.mean())
            print(h,l,*(round(y,6)for y in (l*f.mean(),l*f.std(),delta,delta-l*[.0066,.0053][h],delta-l*[.003,.002][h])))
if __name__=='__main__':
    kernel(samples())

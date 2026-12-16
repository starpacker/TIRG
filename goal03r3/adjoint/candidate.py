"""A candidate can be chosen from pilot inputs; only verify_b.py is needed for the bound."""
from tune import *
from pathlib import Path
base=Path(__file__).resolve().parent
def propose(R=('.00012','.00030'),r=('3e-6','1.5e-6'),D='.9',eps=(.09,.12)):
    packet=np.load(base.parent/'lens/forms.npz')
    B=packet['weight']
    LO=packet['LO']
    c,w,t,rho=weights(R,r,D,B)
    k=np.max(c*(1+rho),0)
    m=np.max(1/(t*B[:,62::-1].T),0)
    vout=[]
    for q in range(2):
        l=LO[62::-1]*np.sqrt(B[q,62::-1])
        l/=np.linalg.norm(l)
        v,eta,loss=tune(c[:,q],w[:,q],t[:,q],l,k[q],eps[q])
        v=v*np.sqrt(eta-.003)
        b=np.r_[v[::-1]*np.sqrt(B[q,:63]),0.]
        vout.append(b)
        print('parity, estimated rank, estimated LO cost',q,v@v,loss)
    b=np.array(vout)
    kk=k*(1+1e-5)
    mm=m/(1-np.array(eps))*(1+1e-5)
    print('k,m0,m',kk,m,mm)
    print('relative LO square',(1-(b@LO)**2/(B@LO**2))*mm/m)
    print('LO rms old, new',np.sqrt(B@LO**2),np.sqrt(B@LO**2-(b@LO)**2))
    assert (B[:,:63]>0).all() and np.all(B[:,63]==0)
    np.savez_compressed(base/'beta.npz',beta=B,b=b,k=kk,m=mm,omega=w,D=D,R=R,r=r,eps=eps)
if __name__=='__main__':propose()

"""Unordered approved static receipts only; generator algebra, no dynamics runs.
Exact score-free trial skew in raw and high-Wick-corrected camera functions.
"""
from static_corrected_camera_ou_coupling import *
from static_low_current_witness import S,CLOSURE
from itertools import combinations

def features(x,b,G,cam):
    # x,b are 6 real sqrt(2)*Fourier components, G is real diffusion Gram.
    scale=np.repeat(np.sqrt(2)*S,2)
    x=x/scale;b=b/scale;G=G/scale[None,:,None]/scale[None,None,:]
    z=x[:,::2]+1j*x[:,1::2]
    F=[];L=[];E=[]
    for i in range(3):
        ix=slice(2*i,2*i+2);r=x[:,ix];v=b[:,ix];gg=G[:,ix,ix]
        F.append((r*r).sum(1));L.append(2*(r*v).sum(1)+2*np.trace(gg,axis1=1,axis2=2))
        E.append(4*np.einsum('ni,nij,nj->n',r,gg,r))
    n=CLOSURE[cam];k=abs(n);w=np.where(n>0,z,z.conj())
    c=np.array([1,1j,-1,-1j]) # real coord derivative factors set separately
    d=np.stack([np.ones(3),1j*np.sign(n)],axis=1).ravel()
    def monomial(deg):
        return np.prod(w**deg[None,:],axis=1)
    ff=monomial(k);gr=np.zeros((len(x),6),complex);hs=np.zeros((len(x),6,6),complex)
    for i in range(6):
        ki=k.copy();ki[i//2]-=1
        if ki[i//2]<0:continue
        gr[:,i]=k[i//2]*d[i]*monomial(ki)
        for j in range(6):
            kj=ki.copy();kj[j//2]-=1
            if kj[j//2]<0:continue
            hs[:,i,j]=k[i//2]*ki[j//2]*d[i]*d[j]*monomial(kj)
    F.append(ff.real);L.append((np.einsum('ni,ni->n',gr,b)+np.einsum('nij,nij->n',hs,G)).real)
    E.append(np.einsum('ni,nij,nj->n',gr.real,G,gr.real))
    return np.array(F).T,np.array(L).T,np.array(E).T

def summarize(F,L,E,kap):
    # stationary population centering is exact, but sample centering here is only diagnostic;
    # combine chain-resolved F,L,FL moments before centering and normalizing.
    a=(F.T@L)/len(F);f=F.mean(0);l=L.mean(0)
    cov=a-np.outer(f,l);skew=(cov-cov.T)/kap**2
    en=E.mean(0)/kap**2
    se=skew/np.sqrt(np.outer(en,en))
    return dict(skew=skew.tolist(),normalized=se.tolist(),energy=en.tolist(),
                mean_l_physical=(l/kap**2).tolist())
def main(R):
    r,h0=PARAM[R];M=FieldStrang(R,r,h0,H).model
    low=np.max(abs(M.keys),axis=1)*3/M.kap<np.sqrt(18.);low|=np.isin(M.K,[9,18,45])
    pr=[prep(M,low,p)for p in PS];out={cam:[[],[]]for cam in CAM}
    for seed in SEEDS[R]:
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz'
        rc=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rc['sha256']
        snap=np.load(p)['snapshots'];root={cam:[[],[]] for cam in CAM}
        for ci in range(N):
            X=snap[1,::15,ci,:];o=[batch(M,X[j:j+3],pr)for j in range(0,len(X),3)]
            x,a,b,G=map(np.concatenate,zip(*o));raw=real(drift(M,X)[:,[p['ip']for p in pr]])
            for cam,ps in CAM.items():
                ids=np.array([2*PS.index(p)+q for p in ps for q in (0,1)])
                for typ,(xx,bb,gg) in enumerate([(x[:,ids],raw[:,ids],np.broadcast_to(np.eye(6),(len(x),6,6))),((x+a)[:,ids],b[:,ids],G[:,ids][:,:,ids])]):
                    root[cam][typ].append(features(xx,bb,gg,cam))
        for cam in CAM:
            for typ in range(2):
                rows=root[cam][typ]
                data=list(map(np.concatenate,zip(*rows)))
                out[cam][typ].append(summarize(*data,M.kap))
    print(R,{cam:[[np.round(np.array(q['normalized'])[:3,3],5).tolist() for q in typ]for typ in out[cam]]for cam in CAM},flush=True)
    (HERE/f'R{R}_static_harmonic_skew_trial.json').write_text(json.dumps(dict(R=R,scope='old fine unordered fixed stride15 per independent root; no new acquisition; trial direct generator skew only, not true Schur or direction KL',labels=['radial1','radial2','radial3','real neutral closure'],types=['raw','corrected'],results=out),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:main(R)

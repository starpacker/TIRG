"""Engineering screen for the local metric. Integrates over static test inputs, no path."""
from static_score import *
def rows(n=96,k=512,seed=1784721):
    rng=np.random.default_rng(seed)
    x=fourier(rng.standard_normal((n,123)))/np.sqrt(K+1.6)
    M=hidden('A')
    w,e,o,p0,v0=columns(x,geom('A',1.))
    beta=np.array([.71,.68,.080,-1.34,.001])
    b=(v0@beta)
    E=e-p0@beta
    for j in range(n):
        eps=fourier(rng.standard_normal((k//2,123)))
        eps=np.vstack([eps,-eps])
        D,dx,dz,vel,R,F,W,p,kappa,a=nodescore(x[j],eps,M)
        t=np.column_stack((real(vel),R,F,W))
        A,r,h0=gram(t,p)
        G=A+r
        ev=np.linalg.eigvalsh(G[:123,:123])
        y=np.zeros(129)
        y[:123]=real(b[j])
        y[-2:]=1+e[j],o[j]
        z=G[:123,:123]
        B=real(b[j])
        # Moment of transferred displacement, at the field of the initial term.
        u=(kappa@y[-2:])[:,None]*a
        c=b[j]-h*hess(st.space(x[j:j+1]),b[j:j+1])[0]
        Bnew=M*c+sig*u
        nxt=(p@norm(Bnew))/k+h0*(B@B)
        yield np.r_[w[j],e[j]**2,o[j]**2,E[j]**2,h0,G[-6:,-6:].diagonal(),
                    A[-2:,-2:].diagonal(),r[-2:,-2:].diagonal(),ev[-1],z[61,61],np.trace(z),B@B,
                    y@A@y,y@r@y,B@z@B,y[-2:]@G[-2:,-2:]@y[-2:],nxt]
def run():
    r=np.array(list(rows()))
    w=r[:,0]/sum(r[:,0])
    y=w@r[:,1:]
    labels='e2 o2 residual2 reject raw_e raw_o vis_e vis_o net_e net_o accept_e accept_o atom_e atom_o spectral00 zero trace b2 joint_accepted joint_rejected velocity weighted next_b2'.split()
    print('Static diagnostic only. Weighted mean, minimum, maximum among nodes.')
    for s,v,m,M in zip(labels,y,r[:,1:].min(0),r[:,1:].max(0)):print(s,v,m,M)
    assert len(labels)==len(y)
if __name__=='__main__':run()

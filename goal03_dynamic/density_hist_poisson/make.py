"""Design an unverified correction via opposite primal and adjoint solves through rank six."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'density_phase_current'))
import graph as g
sys.path.insert(0,str(Path(__file__).resolve().parent))
from proposed_states import *
def solve(work,store):
    hs,nu,wt,div=inventory(work)
    il={h:i for i,h in enumerate(hs)}
    with g.library()as a:
        G=g.Graph(a)
        idx=np.array([il[h]for h in G.words])
        assert np.max(abs(G.q-nu[idx]))<1e-8
        step=div[idx]
        def trans(x):
            return -G.rhs*G.transpose(x*G.lhs)
        op=g.LinearOperator((G.n,G.n),trans,dtype='d')
        mix=G.vec({bytes.fromhex(h):v for h,v,k in read('density_adjoint4/g')})
        gg=G.vec({bytes.fromhex(h):round(k*1e12)/1e12 for h,v,k in read('density_adjoint4/g')})
        assert np.max(abs(gg*G.o*G.w/np.array([prod(factorial(z)for z in Counter(h).values())for h in G.words])-mix))<1e-9
        adj=G.transpose(np.zeros(G.n),1)*G.rhs
        u,info=g.gmres(op,adj,rtol=1e-11,atol=0.,restart=22,maxiter=10)
        assert not info
        r6=u/np.sqrt(G.q)
        d=r6-mix
        print('adjoint',np.linalg.norm(d),flush=True)
        def ax(x):return -G.lhs*G.apply(G.rhs*x)[1]
        L=g.LinearOperator((G.n,G.n),ax,dtype='d')
        pack={}
        diag={}
        for cam,tag in records():
            delta,tau=side(work,cam,tag,wt)
            e=delta[idx]/(2*step)
            rhs=2*step*(e-d)/np.sqrt(G.q)
            wage,info=g.gmres(L,rhs,rtol=1e-10,atol=0.,restart=22,maxiter=10)
            assert not info
            z=G.rhs*wage
            zz=z*G.w
            center,lz=G.apply(z)
            lz*=G.w
            u0=(center+lz@mix)/tau
            v0=e@lz/tau
            cost=(lz/step)@lz/(4*tau)
            diff=center+lz@r6
            assert abs(diff)<1e-9
            print(cam,tag,'center',u0,'paired',v0,'cost',cost,'max',max(abs(z)),flush=True)
            counts=np.array([len(h)for h in G.words])
            powers={j:float(np.dot(wage[counts==j],wage[counts==j]))for j in range(1,7)}
            print('energy',powers,flush=True)
            pack[cam+tag]=z
            diag[cam+tag]=dict(energy=powers,center=u0,linear=v0,cost=cost)
        with (store/'low.npz').open('xb')as f:np.savez(f,**pack)
        with (store/'plan.json').open('x')as f:json.dump(diag,f,indent=1)
if __name__=='__main__':solve(*map(Path,sys.argv[1:3]))

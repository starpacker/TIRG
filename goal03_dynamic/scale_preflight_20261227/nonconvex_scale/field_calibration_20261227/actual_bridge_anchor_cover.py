"""Exact Gaussian mixture root-log Lipschitz anchor covering diagnostic.
Mathematical OU reference nodes only; old anchors nominal, not certified."""
from actual_full_movie_bridge_preburn import *
def run():
 R=5;cam="A";M=FieldStrang(R,PARAM[R][0],0,H).model;m,mu=shift(M,PARAM[R][1]);a=np.repeat(M.K[[M.idx[p]for p in CAM[cam]]]+m,2)
 anchor,logref,lp=math_nodes(a,8,202612290101+R);test,_,_=math_nodes(a,512,202612290899)
 prior=json.loads((HERE/'R5_A_actual_full_movie_bridge_preburn_0p04.json').read_text());rev=prior['roots'][1];ratio=np.min(np.array(rev['root_marginal_nominal_ratio_to_reference']),1);logam=logref-lp+np.log(ratio)
 # q/M >=a anchor (nominal only). normalized y / detector SD is whitening.
 z=anchor[:,:,0::2]+1j*anchor[:,:,1::2];w=test[:,:,0::2]+1j*test[:,:,1::2];iv=1/NVAR;norm1=np.sum(abs(w)**2*iv[None,None],axis=(1,2));norm2=np.sum(abs(z)**2*iv[None,None],axis=(1,2));cross=np.einsum('ntp,mtp,p->nmp',w.conj(),z,iv)
 normal=np.sqrt(np.maximum(0,norm1[:,None]+norm2[None]-2*cross.real.sum(2)))
 # orbit all exact translations evaluated on finite grid; min over grid is conservative upper on distance.
 th=np.arange(64)*2*np.pi/64;angles=np.array(np.meshgrid(th,th,indexing='ij')).reshape(2,-1).T;ph=np.exp(1j*angles@np.array(CAM[cam])[:,:2].T)
 best=np.full(cross.shape[:2],-np.inf)
 for j in range(0,len(ph),64):best=np.maximum(best,np.max(np.einsum('nmp,kp->nmk',cross,ph[j:j+64]).real,2))
 orb=np.sqrt(np.maximum(0,norm1[:,None]+norm2[None]-2*best))
 def quant(x):return np.quantile(x,[0,.1,.5,.9,1]).tolist()
 r=np.sqrt(-2*logam);bound=-.5*(r[None]+orb)**2;loss=(bound-logam[None]).max(1)
 out=dict(scope='anchor lower bounds NOMINAL; exact root log Lipschitz for Gaussian mixtures, orbit covering mathematical nodes; no certification or new acquisitions',anchors=8,math_test_nodes=512,anchor_log_normalized_density=logam.tolist(),distance_plain=quant(normal.min(1)),distance_orbit=quant(orb.min(1)),best_log_penalty=quant(loss),best_log_bound=quant(bound.max(1)))
 (HERE/'R5_A_actual_bridge_anchor_cover.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run()

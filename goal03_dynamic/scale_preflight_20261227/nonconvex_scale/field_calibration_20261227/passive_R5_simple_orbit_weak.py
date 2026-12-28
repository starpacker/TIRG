"""Simple primal OU only: actual R5 weak-form mean and full orbit b residual.
Same frozen old dual, existing 512-node static rules; no physical acquisitions.
"""
from passive_conditional_dual_shell_R5 import *
from itertools import permutations,product
def run():
 R=5;M=FieldStrang(R,PARAM[R][0],0,H).model
 pre=list(setup(M));ip,iq,il=pre[:3];pre[3]=pre[3]*((ip!=M.i0)&(iq!=M.i0)&(il!=M.i0))[None,:];ex=expanded(M,pre)
 old=json.loads((HERE/'fn_history_signed_conditional/R5_SIGNED_NEUTRAL_RESIDUAL_NOMINAL.json').read_text())['records']
 rr=[]
 for perm in permutations(range(3)):
  for sig in product((-1,1),repeat=3):
   mat=np.eye(3,dtype=int)[list(perm)]*np.array(sig)[:,None];rr.append(np.array([M.idx[tuple(mat@p)]for p in M.keys]))
 assert len(rr)==48
 results=[]
 for j,seed in enumerate(ROOTS):
  X,lw,_=proposal(M,9,seed);w=np.exp(lw-logsumexp(lw));spl,_=conditional(M,ROOTS[1-j]);beta=np.asarray(old[j]['beta'])
  vals=[]
  for st in range(0,len(X),4):
   Y=X[st:st+4];B=drift(M,Y);P,A=decompose(M,Y,B)
   _,G=get(M,Y,ex);G=G[:,:len(ex[3]),:];G[:,:,M.i0]=0.
   V=A+np.einsum('nki,k->ni',G,beta)
   Fchi=-np.einsum('ni,ni->n',A,P.conj()).real+spl(Y[:,M.i0].real,1)+spl(Y[:,M.i0].real)*P[:,M.i0].real
   Lp=np.einsum('nki,ni->nk',G,P.conj()).real;ac=Fchi-Lp@beta
   chi=np.einsum('nki,ni,k->n',G,Y.conj(),beta).real/3
   Bs=[];Cs=[];Ds=[]
   for rid in rr:
    p=evaluate(M,Y[:,rid],P[:,rid],'B')[:,:,1]
    weak=evaluate(M,Y[:,rid],(P+V)[:,rid],'B')[:,:,1]-p
    direct=evaluate(M,Y[:,rid],B[:,rid],'B')[:,:,1]-p-chi[:,None]*p
    Bs.append(p);Cs.append(weak);Ds.append(direct)
   vals.append(np.stack((np.mean(Bs,axis=0),np.mean(Cs,axis=0),np.mean(Ds,axis=0),Bs[-1],Cs[-1],Ds[-1],np.broadcast_to(ac[:,None],(len(Y),len(PAIRS)))),axis=2))
  q=np.concatenate(vals);mean=np.einsum('n,nki->ki',w,q);RMS=np.sqrt(np.einsum('n,nki->ki',w,q*q));cov=np.einsum('n,nk,nk->k',w,q[:,:,0],q[:,:,6]);eta=9+PARAM[R][0];aRMS=RMS[:,6];center=mean[:,1]+cov/(4*eta);radius=RMS[:,0]*aRMS/(4*eta)
  v=dict(held=j,columns=['b_projected','C_weak_projected','C_direct_projected','b_single','C_weak_single','C_direct_single','a'],mean=mean.tolist(),rms=RMS.tolist(),nominal_interval=np.stack((center-radius,center+radius),axis=-1).tolist(),weak_vs_direct_mean_difference=(mean[:,1]-mean[:,2]).tolist())
  results.append(v);print(j,'B projected',RMS[[2,4,5],0], 'weak C',mean[[2,4,5],1],'brackets',np.stack((center-radius,center+radius),-1)[[2,4,5]],flush=True)
  (HERE/'R5_PASSIVE_SIMPLE_ORBIT_WEAK.json').write_text(json.dumps(dict(scope='static known Gibbs mathematical diagnostic, no strict integration, same frozen dual simple OU primal, no new acquisition',rows=results),indent=2)+'\n')
run()

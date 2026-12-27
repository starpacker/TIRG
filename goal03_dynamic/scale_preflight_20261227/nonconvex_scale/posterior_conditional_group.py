"""Extra exact conditional symmetry controls: independent hidden temporal reversal and zero sign.
Original passive model, old approximate potentials; diagnostic only."""
from posterior_conditional_symmetry import *
from itertools import product
def run(seed=202612270647,ncam=8,nrep=24):
    rng=np.random.default_rng(seed);J=Jensen(1.75);t=time.time()
    C=(rng.normal(size=(ncam,3,5))+1j*rng.normal(size=(ncam,3,5)))/np.sqrt(2);C=np.einsum('kij,bkj->bki',J.L,C)
    hidden=np.ones(N,bool)
    for i in camera:hidden[i]=hidden[N-1-i]=False
    transforms=list(product(range(2),repeat=4)) # mean reverse, global inversion, hidden reversal, zero sign
    configs={'raw':lambda a,b,d,e:a==b==d==e==0,
             'joint':lambda a,b,d,e:d==e==0,
             'joint_hidden_reverse':lambda a,b,d,e:e==0,
             'joint_zero_sign':lambda a,b,d,e:d==0,
             'joint_both':lambda a,b,d,e:True}
    output=[];wout=[]
    for i,camv in enumerate(C):
        cm=np.repeat(camv[None],nrep,axis=0);X=ou_path(rng,nrep,J,cm);m=conditional_mean(J,cm);z=X-m
        ps=[];ws=[]
        # use mean reversed and global signs; hidden reversal leaves conditional Gaussian law invariant
        for a,b,d,e in transforms:
            zz=z.copy()
            if d:zz[:,:,hidden]=zz[::-1,:,hidden]
            if e:zz[:,:,i0]*=-1
            y=(m[::-1]if a else m)+(-zz if b else zz)
            p,w=vals(y[::2],J,2*dt);ps.append((-1 if a else 1)*p);ws.append(w)
        P=np.stack(ps,axis=1);W=np.stack(ws,axis=1)
        rows=[];norm=[]
        for k,crit in configs.items():
            take=[j for j,abde in enumerate(transforms)if crit(*abde)]
            rows.append(P[:,take].mean(1));norm.append(W[:,take].mean(1))
        U=np.stack(rows,axis=1);V=np.stack(norm,axis=1);output.append(U);wout.append(V)
        print(i,'conditional sd',U.std(0),'mean',U.mean(0)/V.mean(0),'elapsed',time.time()-t,flush=True)
    A=np.stack(output);B=np.stack(wout);var=A.var(1,ddof=1).mean(0)
    results=[]
    for j,(k,crit) in enumerate(configs.items()):
        count=sum(crit(*x)for x in transforms)
        results.append(dict(method=k,eval_count=count,pooled_conditional_SD=float(var[j]**.5),variance_gain=float(var[0]/var[j]),cost_normalized_gain=float(var[0]/var[j]/count),conditional_estimates=(A[:,:,j].mean(1)/B[:,:,j].mean(1)).tolist()))
    res=dict(scope='original physical path likelihood and approximate old potentials; exact conditional Gaussian invariants, finite-grid diagnostics only',seed=seed,ncam=ncam,nrep=nrep,dt=2*dt,results=results,elapsed=time.time()-t)
    (here/'posterior_conditional_group.json').write_text(json.dumps(res,indent=2)+'\n');np.savez_compressed(here/f'posterior_conditional_group_{seed}.npz',camera=C,rows=A,weights=B)
    print(res,flush=True)
if __name__=='__main__':run()

"""Second polynomial Picard trial; no physical path purchase; numerical envelope feasibility."""
from fixed_witness_picard_envelope import *
def run(seed=202612270641,n=256,h=.001):
    t=time.time();rng=np.random.default_rng(seed);C=RefChain(h);W=Dual(C);X,p=sample(rng,n);Y=X.copy();Z=np.zeros_like(Y);Z2=np.zeros_like(Y);Ct=cdr(Y);C1=Ct.copy()
    Yt=[Y.copy()];Zt=[Z.copy()];Z2t=[Z2.copy()];E=np.zeros(n);Et=[E.copy()];Rt=np.zeros(n);sub=round(.004/h);nt=round(.016/h)
    for k in range(nt):
        yn=C.a*Y+C.c*realnoise(rng,n,N);cn=cdr(yn);zn=C.a*Z+C.beta*(Ct+cn)
        c1n=cdr(yn+zn);z2n=C.a*Z2+C.beta*((C1-Ct)+(c1n-cn))
        rn=np.linalg.norm(cdr(yn+zn+z2n)-c1n,axis=1)
        E=np.exp(-h)*E+(-np.expm1(-h))*(Rt+rn)/2
        Y,Z,Z2,Ct,C1,Rt=yn,zn,z2n,cn,c1n,rn
        if (k+1)%sub==0:Yt.append(Y.copy());Zt.append(Z.copy());Z2t.append(Z2.copy());Et.append(E.copy())
    Y=np.array(Yt);Z=np.array(Zt);Z2=np.array(Z2t);Et=np.array(Et);trial=Y+Z+Z2
    Taylor=W.phi(trial)-W.phi(Y)-dphi(W,Y,Z);grad=gradfilm(W,trial)
    first=np.sum(np.linalg.norm(grad,axis=2)*Et,axis=0);second=higher(W,trial,Et);bound=np.abs(Taylor)+first+second
    res=dict(scope='second polynomial Picard numerical OU trial; exact continuum envelope structure, numerical quadrature and population not certified',seed=seed,n=n,proposals=p,h=h,T=.016,final_error_envelope_RMS=float(np.mean(E*E)**.5),explicit_remainder_RMS=float(np.mean(Taylor*Taylor)**.5),linear_residual_envelope_RMS=float(np.mean(first*first)**.5),higher_envelope_RMS=float(np.mean(second*second)**.5),total_RMS=float(np.mean(bound*bound)**.5),median=float(np.median(bound)),elapsed=time.time()-t)
    (here/'fixed_witness_picard_second.json').write_text(json.dumps(res,indent=2)+'\n');print(res,flush=True)
if __name__=='__main__':run()

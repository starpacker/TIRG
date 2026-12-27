"""Second Picard conditional active tangent and deterministic error-envelope screen.
No true active/physical trajectory; numerical OU and polynomial trial only."""
from fixed_witness_picard_envelope import *
c=41.2
def bc(X):
    F,KF=M.field(np.stack([X,K*X]));v=M.modes(F*KF)-.5*K*M.modes(F*F)-c*.5*M.modes(F*F);v[:,i0]-=c;return v
def DC(X,v):
    F,V=M.field(np.stack([X,v]));return (mref-1)*v-.5*M.modes(F*F*V)
def grad_error(W,film,V,E,Ev):
    out=np.zeros(film.shape[1])
    for ix,pairs,patterns in W.noise_terms:
        for t,w,fc,ct in patterns:
            v=[np.abs(film[t[i],:,ix[i]])for i in range(4)]
            for i in range(4):
                magv=np.abs(V[t[i],:,ix[i]])+Ev[t[i]];rem=[j for j in range(4)if j!=i]
                for k in range(1,4):
                    for sel in combinations(rem,k):
                        a=magv.copy()
                        for j in rem:a*=E[t[j]]if j in sel else v[j]
                        out+=abs(w)*a
            for cc,(i,j,k,l)in zip(fc,pairs):
                out+=abs(w*cc)*((np.abs(V[t[k],:,ix[k]])+Ev[t[k]])*E[t[l]]+(np.abs(V[t[l],:,ix[l]])+Ev[t[l]])*E[t[k]])
    return out
def run(seed=202612270641,n=256,h=.001):
    t=time.time();rng=np.random.default_rng(seed);C=RefChain(h);W=Dual(C);X,p=sample(rng,n);Y=X.copy();Z1=np.zeros_like(Y);Z2=np.zeros_like(Y);V0=np.zeros_like(Y);V2=np.zeros_like(Y);Ct=cdr(Y);C1=Ct.copy();bt=bc(Y);bt1=bt.copy();E=np.zeros(n);Ev=np.zeros(n);rt=np.zeros(n);rvt=np.zeros(n)
    Yt=[Y.copy()];X2t=[Y.copy()];V0t=[V0.copy()];V2t=[V2.copy()];Et=[E.copy()];Evt=[Ev.copy()];sub=round(.004/h);nt=round(.016/h)
    Bquad=np.sqrt(K.sum()*K.max())+c*np.sqrt(N)/2
    for k in range(nt):
        yn=C.a*Y+C.c*realnoise(rng,n,N);cn=cdr(yn);zn=C.a*Z1+C.beta*(Ct+cn);c1n=cdr(yn+zn);z2n=C.a*Z2+C.beta*((C1-Ct)+(c1n-cn));x1=yn+zn;x2=x1+z2n
        b0n=bc(yn);v0n=C.a*V0+C.beta*(bt+b0n);b1n=DC(x1,v0n)+bc(x1);v2n=C.a*V2+C.beta*(bt1+b1n)
        rn=np.linalg.norm(cdr(x2)-c1n,axis=1);En=np.exp(-h)*E+(-np.expm1(-h))*(rt+rn)/2
        rv=DC(x2,v2n)+bc(x2)-b1n
        maxF=np.sum(np.abs(x2),axis=1);maxGrad=np.sum(np.sqrt(K)*np.abs(x2),axis=1)
        muDB=np.sqrt(N)*En*maxF+.5*N*En*En
        muB=(2*np.sqrt(K.max())*maxGrad+c*maxF)*En+Bquad*En*En
        rvn=np.linalg.norm(rv,axis=1)+muDB*np.linalg.norm(v2n,axis=1)+muB
        Evn=np.exp(-h)*Ev+(-np.expm1(-h))*(rvt+rvn)/2
        Y,Z1,Z2,V0,V2,Ct,C1,bt,bt1,E,Ev,rt,rvt=yn,zn,z2n,v0n,v2n,cn,c1n,b0n,b1n,En,Evn,rn,rvn
        if (k+1)%sub==0:Yt.append(Y.copy());X2t.append(x2.copy());V0t.append(V0.copy());V2t.append(V2.copy());Et.append(E.copy());Evt.append(Ev.copy())
    Y=np.array(Yt);X2=np.array(X2t);V0=np.array(V0t);V2=np.array(V2t);Et=np.array(Et);Evt=np.array(Evt)
    delta=dphi(W,X2,V2)-dphi(W,Y,V0);g=gradfilm(W,X2);first=np.sum(np.linalg.norm(g,axis=2)*Evt,axis=0);higher=grad_error(W,X2,V2,Et,Evt);B=np.abs(delta)+first+higher
    out=dict(scope='OU-driven second Picard active tangent of original coordinate representation, numerical deterministic-error envelope feasibility only',seed=seed,n=n,proposals=p,h=h,T=.016,physical_state_envelope_RMS=float(np.mean(E*E)**.5),tangent_envelope_RMS=float(np.mean(Ev*Ev)**.5),explicit_OU_difference_RMS=float(np.mean(delta*delta)**.5),linear_tangent_error_RMS=float(np.mean(first*first)**.5),observer_gradient_error_RMS=float(np.mean(higher*higher)**.5),total_bound_RMS=float(np.mean(B*B)**.5),median=float(np.median(B)),elapsed=time.time()-t)
    (here/'fixed_witness_active_picard.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()

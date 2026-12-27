"""Passive Picard pathwise residual mechanism and numerical envelope screen.
OU-driven polynomial trial only, no actual physical trajectory needed. No continuum certificate."""
from fixed_witness_tangent_residual import *
def cdr(X):return (mref-1)*X-M.modes(M.field(X)**3)/6
def gradfilm(W,film):
    g=np.zeros_like(film)
    for ix,pairs,patterns in W.noise_terms:
        for t,w,fc,ct in patterns:
            v=[film[t[i],:,ix[i]]for i in range(4)]
            for i in range(4):
                a=w*np.prod([v[j]for j in range(4)if j!=i],axis=0)
                for cc,(j,k,l,m)in zip(fc,pairs):
                    if i==l:a-=w*cc*v[m]
                    if i==m:a-=w*cc*v[l]
                g[t[i],:,N-1-ix[i]]+=a/2;g[t[i],:,ix[i]]+=a.conj()/2
    return g
def higher(W,film,E):
    # exact absolute bound for terms of order >=2 in difference with per-frame L2 caps E
    out=np.zeros(film.shape[1])
    for ix,pairs,patterns in W.noise_terms:
        for t,w,fc,ct in patterns:
            v=[np.abs(film[t[i],:,ix[i]])for i in range(4)]
            for k in range(2,5):
                for sel in combinations(range(4),k):
                    a=np.ones(len(out))
                    for i in range(4):a*=E[t[i]]if i in sel else v[i]
                    out+=abs(w)*a
            for cc,(i,j,k,l)in zip(fc,pairs):out+=abs(w*cc)*E[t[k]]*E[t[l]]
    return out
def run(seed=202612270641,n=256,h=.001):
    t=time.time();rng=np.random.default_rng(seed);C=RefChain(h);W=Dual(C);X,p=sample(rng,n);Y=X.copy();Z=np.zeros_like(Y);Ct=cdr(Y);Yt=[Y.copy()];Zt=[Z.copy()];E=np.zeros(n);Et=[E.copy()]
    # path equation exact in continuum: e=Xphys-(Y+Z), e'=B0(Xphys)-B0(Y+Z)+r, ||e(t)||<=∫exp(-λ(t-s))||r(s)||ds.
    # this evaluates numerical OU/Picard and trapezoidal quadrature of envelope only.
    Rt=np.zeros(n);sub=round(.004/h);nt=round(.016/h)
    for k in range(nt):
        yn=C.a*Y+C.c*realnoise(rng,n,N);cn=cdr(yn);zn=C.a*Z+C.beta*(Ct+cn)
        rn=np.linalg.norm(cdr(yn+zn)-cn,axis=1)
        E=np.exp(-h)*E+(-np.expm1(-h))*(Rt+rn)/2
        Y,Z,Ct,Rt=yn,zn,cn,rn
        if (k+1)%sub==0:Yt.append(Y.copy());Zt.append(Z.copy());Et.append(E.copy())
    Y=np.array(Yt);Z=np.array(Zt);Et=np.array(Et);trial=Y+Z
    Taylor=W.phi(trial)-W.phi(Y)-dphi(W,Y,Z);grad=gradfilm(W,trial)
    first=np.sum(np.linalg.norm(grad,axis=2)*Et,axis=0);second=higher(W,trial,Et);bound=np.abs(Taylor)+first+second
    res=dict(scope='OU-driven numerical first Picard trial, exact deterministic envelope identities evaluated with unpriced quadrature; no continuum or population certificate',seed=seed,n=n,proposals=p,h=h,T=.016,final_error_envelope_RMS=float(np.mean(E*E)**.5),taylor_remainder_RMS=float(np.mean(Taylor*Taylor)**.5),linear_residual_envelope_RMS=float(np.mean(first*first)**.5),higher_envelope_RMS=float(np.mean(second*second)**.5),total_RMS=float(np.mean(bound*bound)**.5),median=float(np.median(bound)),elapsed=time.time()-t)
    (here/'fixed_witness_picard_envelope.json').write_text(json.dumps(res,indent=2)+'\n');print(res,flush=True)
if __name__=='__main__':run()

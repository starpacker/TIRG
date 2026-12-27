"""Deterministic subset finite-g transformed drift Jacobian checks.
First stored snapshot per chain and level, all six archived roots; no new dynamics.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,CAM,drift
from static_quadratic_field_redefinition import precompute,realcols,inner,sha
from pathlib import Path
import numpy as np,json
HERE=Path(__file__).resolve().parent
def analyze(R):
    r,H0=PARAM[R];M=FieldStrang(R,r,H0,H).model;g=M.g;K=M.K;u=M.u;kap=M.kap
    out=[]
    for seed in SEEDS[R]:
        src=HERE/f'R{R}_static_drift_{seed}_snapshots.npz'
        rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text())
        assert sha(src)==rec['sha256']
        a=np.load(src)['snapshots']
        for level in range(2):
            for c in range(N):
                X=a[level,0,c];Y=M.field(X[None])[0];KY=M.field((X*K)[None])[0];B=drift(M,X[None])[0];BY=M.field(B[None])[0]
                contraction=float(abs(g)*np.max(abs(Y)))
                if contraction>=1:
                    out.append(dict(seed=seed,level=level,c=c,status="noncontractive inverse bound, retained"));continue
                def mult(V,F):return M.modes(M.field(V)*F[None])
                for cam,ps in CAM.items():
                    E=realcols(precompute(M,ps)[-1])[None,:,:][0].T # six x N real unit directions
                    U=E.copy()
                    for it in range(100):
                        V=E-g*mult(U,Y)
                        if np.max(np.linalg.norm(V-U,axis=1))<1e-12:
                            U=V;break
                        U=V
                    res=float(np.max(np.linalg.norm(U+g*mult(U,Y)-E,axis=1)))
                    assert res<1e-10
                    def Db(V):
                        DF=mult(V,KY)+mult(V*K,Y)-K*mult(V,Y)
                        return -(K+r)*V-u/2*mult(V,Y*Y)+g*DF
                    def J(V):return V+g*mult(V,Y)
                    raw=Db(E);trans=J(Db(U))+g*mult(U,BY)
                    rawlow=(E.conj()@raw.T).real
                    trlow=(E.conj()@trans.T).real
                    out.append(dict(seed=seed,level=level,c=c,cam=cam,status="complete",contraction=contraction,
                        inverse_residual=res,inverse_error_bound=res/(1-contraction),
                        direct_curl_phys_frob2=float(np.sum((rawlow-rawlow.T)**2)/kap**4),
                        finite_g_transformed_additive_curl_phys_frob2=float(np.sum((trlow-trlow.T)**2)/kap**4)))
    data=dict(scope="deterministic subset of same frozen static snapshots, no sampling/arrow; first stored state per chain and level",R=R,rows=out)
    (HERE/f'R{R}_static_finite_g_transformed_curl.json').write_text(json.dumps(data,indent=2)+"\n")
    for cam in CAM:
        z=[row for row in out if row.get("cam")==cam and row["level"]==1]
        print(R,cam,len(z),np.mean([r["direct_curl_phys_frob2"] for r in z]),np.mean([r["finite_g_transformed_additive_curl_phys_frob2"] for r in z]),max(r["contraction"] for r in z),max(r["inverse_error_bound"] for r in z),flush=True)
if __name__=="__main__":
    for R in PARAM:analyze(R)


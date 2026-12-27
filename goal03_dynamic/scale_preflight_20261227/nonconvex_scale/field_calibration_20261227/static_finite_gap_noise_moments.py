"""Analytic Gaussian single-frame fourth moments and nominal film KL lower diagnostics."""
from static_drift_moment_diagnostic import *
from static_low_current_witness import S,CLOSURE
from math import comb,factorial
def cmom(z,a,b,v):
    return sum(comb(a,j)*comb(b,j)*factorial(j)*v**j*z**(a-j)*z.conj()**(b-j)for j in range(min(a,b)+1))
def fourth(M,X,cam):
    ids=[M.idx[p]for p in CAM[cam]];rates=M.K[ids]+M.m[0];z=X[:,ids]/S
    var=np.array([NOISE[int(M.K[i])]for i in ids])/(S*S)
    mn=var+1/(S*S*rates)
    radial=sum(comb(4,k)*(-mn)**(4-k)*cmom(z,k,k,var)for k in range(5)).real
    n=CLOSURE[cam];w=np.where(n>0,z,z.conj());k=abs(n)
    closure=sum(comb(4,j)*np.prod(np.stack([cmom(w[:,i],int(k[i]*j),int(k[i]*(4-j)),var[i])for i in range(3)],axis=1),axis=1)for j in range(5)).real/16
    assert min(radial.min(),closure.min())>-1e-8
    return np.c_[radial,closure]
def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;d=json.loads((HERE/f'R{R}_static_finite_gap_bilinear_control.json').read_text())['roots'];out=[]
    for i,seed in enumerate(SEEDS[R]):
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256'];snap=np.load(p)['snapshots'];lev=[]
        for l in range(2):
            data=np.concatenate([snap[l,:,c,:]for c in range(N)])
            f4=np.array([fourth(M,data,cam).mean(0)for cam in CAM]);den=4*np.sqrt(f4[:,:3]*f4[:,3:])
            o=d[i]['coarse_fine'][l];x=np.array(o['mean'])[...,2];e=np.array(o['product_error_nominal']);se=np.array(o['chain_SE'])[...,2]
            low=np.maximum(abs(x)-e,0)**2/den;low2=np.maximum(abs(x)-e-2*se,0)**2/den
            lev.append(dict(fourth_moment=f4.tolist(),nominal_KL_lower=low.tolist(),sensitivity_minus_2_chain_SE=low2.tolist()))
        out.append(lev)
    print(R,'B nominal and minus 2 SE sensitivity μnat',[(np.array(q[1]['nominal_KL_lower'])[1]*1e6).tolist()for q in out],[(np.array(q[1]['sensitivity_minus_2_chain_SE'])[1]*1e6).tolist()for q in out],flush=True)
    (HERE/f'R{R}_static_finite_gap_noise_moments.json').write_text(json.dumps(dict(R=R,scope='exact conditional Gaussian moment algebra, static finite-step plug-in not certified, 2SE sensitivity not confidence bound',roots=out),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:
        if (HERE/f'R{R}_static_finite_gap_bilinear_control.json').exists():main(R)

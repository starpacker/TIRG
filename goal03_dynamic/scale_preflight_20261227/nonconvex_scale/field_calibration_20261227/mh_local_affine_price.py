"""Fixed-drive affine-removal KL and tail, using inherited H(.55) TV only.
No new samples. Each interior center is conditioned on all other latent values."""
from mh_local_curvature_tail import *
def pairdev(p):
    chi=R(2**(p//2)*math.factorial(p//2))**(R(1)/p)
    drift=iv.exp(R('.55')/p)*(iv.sqrt(2*p*(46+norm_R(p)))+iv.sqrt(2)*norm_f(p))
    return iv.sqrt(2*h)*chi+h*drift
def zero(p):return norm_c(p)/(nu*g*k)
def norm_q(p):return (g*k/2)*zero(2*p)*pairdev(4*p)**2
def main2():
    rows=[]
    for c0 in ['.005','.01','.015','.02','.025','.03','.04','.05','.1']:
        c=R(c0)
        tail,p=min((upper(3*(norm_q(p)/c)**p+tv),p)for p in range(2,34,2))
        # p'|H proportional to p|H exp(-clip(q,-c,c)).
        # Conditional KL exact tilted-normalizer + mean; exponent remainder.
        kl=upper(R(3)/2*iv.exp(2*c)*(norm_q(2)**2+c*c*tv))
        pa=upper(iv.exp(6*c)*(R(tail.numerator)/tail.denominator))
        rows.append({'clip_nat':float(c0),'true_nonaffine_tail_upper':float(tail),'affine_reference_nonaffine_tail_upper':float(pa),'joint_KL_to_affine_reference_upper':float(kl),'selected_p':p})
    out={'scope':'three original interior frame pairs, norm and TV inherited; latent conditional affine-removal error, NOT full forward/reverse KL','H_cap_residual_second_moment_upper':float(upper(norm_q(2)**2)),'rows':rows}
    print(json.dumps(out,indent=2));return out
if __name__=='__main__':
    out=main2();(Path(__file__).parent/'MH_LOCAL_AFFINE_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')

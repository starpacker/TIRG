"""Frozen R4 ideal-law iid passive static confidence interval, no arrow.
Maurer-Pontil (2009) Thm4, two moments and both signs, Bonferroni.
"""
import json
from pathlib import Path
from passive_iid_static_certificate import F,lower_exp,upper_exp,up_sqrt,down_sqrt,exact_square,np,modes
R=4;r=F('-0.170406427386246');m=F('1.2');N=32768;seed=202612270823;u=F(4,3);C=F(21);caps=[F(40),F(4,5)];logt=F('5.076')
def constants():
    _,K=modes(R);V=sum(1/(F(int(k))+m)for k in K);D=(m-r)*V/2-u*V*V/8;E=F(3,2)/u*(m-r)**2
    assert upper_exp(E-D)<C and lower_exp(logt)>160
    d=int(np.count_nonzero(K==9));assert d==6
    ts=[m/4,F(d)*(9+m)/4];mgf=[F('1.415'),F(8)]
    tails=[C*a/(t*lower_exp(t*b))for a,t,b in zip(mgf,ts,caps)]
    return dict(density_ratio_upper=C,jensen_log_weight=D,log_envelope=E,caps=caps,tail_upper=tails,log_upper=logt)
def run(path):
    path=Path(path);meta=json.loads(path.with_suffix('.json').read_text());assert meta['R']==R and F(str(meta['r']))==r and F(str(meta['m']))==m and meta['seed']==seed and meta['n']==N and meta['complete']
    X=np.load(path)['X'];keys,K=modes(R);i0=np.flatnonzero(K==0)[0];shell=np.flatnonzero(K==9);assert len(X)==N
    P=constants();S=[F(0),F(0)];SS=[F(0),F(0)]
    for row in X:
        vals=[min(caps[0],exact_square(row[i0])),min(caps[1],sum(map(exact_square,row[shell]))/len(shell))]
        for j,v in enumerate(vals):S[j]+=v;SS[j]+=v*v
    M=[s/N for s in S];V=[(s-q*q/N)/(N-1)for s,q in zip(SS,S)]
    rad=[up_sqrt(2*v*logt/N)+7*b*logt/(3*(N-1))for v,b in zip(V,caps)]
    lo=[max(F(0),x-y)for x,y in zip(M,rad)];hi=[x+y+z for x,y,z in zip(M,rad,P['tail_upper'])]
    assert lo[1]>0;ratio=[lo[0]/hi[1],hi[0]/lo[1]]
    pilo=F('3.1415926535897932384626');pihi=F('3.1415926535897932384627')
    xi=[down_sqrt(max(F(0),ratio[0]-1))/(2*pihi),up_sqrt(max(F(0),ratio[1]-1))/(2*pilo)]
    out=dict(scope='95% simultaneous conditional ideal iid Maurer-Pontil empirical Bernstein interval; exact stored-float clipped means/variances; numerical rejection/Gaussian arithmetic not independently enclosed',
    citation='https://arxiv.org/abs/0907.3740 Theorem 4',R=R,r=str(r),m=str(m),n=N,seed=seed,constants={k:[str(v)for v in z]if isinstance(z,list)else str(z)for k,z in P.items()},clipped_mean=[str(v)for v in M],unbiased_sample_variance=[str(v)for v in V],radius=[str(v)for v in rad],moment_intervals=[[str(a),str(b)]for a,b in zip(lo,hi)],xi_interval=list(map(str,xi)),xi_display=list(map(float,xi)),ideal_iid_static_equivalence_pass=bool(F('.255')<=xi[0] and xi[1]<=F('.305')))
    path.with_name(path.stem+'_conditional_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:run(sys.argv[1])
    else:print({k:[float(v)for v in z]if isinstance(z,list)else float(z)for k,z in constants().items()})

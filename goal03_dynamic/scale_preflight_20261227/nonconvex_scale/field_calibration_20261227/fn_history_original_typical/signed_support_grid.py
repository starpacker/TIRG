"""Exact rational joint support certificate for original H=0 R3.
Reads frozen source rows and independently protected 9x9 source-aware forms.
Floating proposals ONLY; final inequality repriced with exact fractions.
No physical steps. No claim in absence of verified original matrix hash.
"""
from fractions import Fraction as F
from math import factorial,isqrt,sqrt as fsqrt
from pathlib import Path
import argparse,gzip,json,hashlib,sys
sys.set_int_max_str_digits(0)
import numpy as np
from scipy.optimize import minimize_scalar
HERE=Path(__file__).resolve().parent
h=F('.004'); aa=F('47.974'); bb=F('32.948'); Cder=F('565.493'); cap=F('.440748263061116'); S0u=F('.106333973769486')
k=F('.357'); dmass=144*k-F('43.27802432937124')
eps=F('.345526233362120686'); TU=F('.000000060485487861462305')/h
def expneg(x):
    assert 0<=x<=1
    lo=sum((-x)**j/factorial(j) for j in range(32))
    return lo,lo+x**32/factorial(32)
def Kbounds(t):
    ea=expneg(aa*t); eb=expneg(bb*t)
    return (eb[0]-ea[1])/(aa-bb),(eb[1]-ea[0])/(aa-bb)
def coeff(t=F('.00075')):
    Klo=Kbounds(h)[0]
    Hhi=((1-expneg(bb*h)[0])/bb-(1-expneg(aa*h)[1])/aa)/(aa-bb)
    eba=expneg(bb*(h-t)); ebb=expneg(bb*h); eaa=expneg(aa*(h-t)); eab=expneg(aa*h)
    dl=((eba[0]-ebb[1])/bb-(eaa[1]-eab[0])/aa)/(aa-bb)
    du=((eba[1]-ebb[0])/bb-(eaa[0]-eab[1])/aa)/(aa-bb)
    assert 0<=dl<=du
    eu=sum(t/F(128)*t*F(i+1,128)*Kbounds(h-t*F(i,128))[1] for i in range(128))
    return Klo/h,dl/(2*h),(Cder*eu+cap*(Hhi-dl)+(du-dl)*S0u)/(2*h)
def root_up(v,scale=10**60):
    assert v>=0
    x=isqrt(v.numerator*scale*scale//v.denominator)
    return F(x+(x*x*v.denominator<v.numerator*scale*scale),scale)
def qform(v,A):
    return sum(v[i]*A[i][j]*v[j] for i in range(len(v)) for j in range(len(v)))
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def rat(x,scale=10**12): return F(round(float(x)*scale),scale)
source_path=HERE/'SIGNED_SOURCE_ROWS.json.gz'
sdata=json.load(gzip.open(source_path,'rt'))
center=list(map(F,sdata['source_center']))
V=[list(map(F,row)) for row in sdata['gram']]
a,b,c=coeff()
erv=[F(0),a,F(0),b]
yc=-(dot(erv,center)+c)
yr=eps*root_up(qform(erv,V))
xl=-center[0]-eps*root_up(V[0][0]); xu=-center[0]+eps*root_up(V[0][0])
yl=yc-yr; yu=yc+yr
assert xl>0 and yl>0
# A true optimum t=sqrt(y/x) for y=-a*ell-b*S0-c lies in this interval.
tmin=F(4); tmax=F(22)
assert tmin*tmin<=yl/xu and tmax*tmax>=yu/xl
def source_support(forms,w):
    A=forms['A']; C=forms['C']; residual=forms['cost']
    vf=qform(w,V); assert vf>0
    coeff2=dmass/vf
    wn=np.array(list(map(float,w)))
    H=forms['H']; B=H[1:5,1:5]
    z0=np.linalg.solve(B,-H[1:5,0])
    z1=np.linalg.solve(B,-H[1:5,5:]@wn)
    e0=np.r_[1,z0,np.zeros(4)]; e1=np.r_[0,z1,wn]
    h0=float(e0@H@e0); h1=float(e0@H@e1); h2=float(e1@H@e1)
    d2=float(coeff2); kf=float(k)
    rscale=fsqrt(max(abs(h0),1e-30)/max(abs(h2),1e-30))
    rscale=min(max(rscale,1e-12),1e13)
    def vec(lam):return e0+lam*e1
    def f(lam):
        u=vec(lam)
        inv=max(float(u@forms['Cf']@u),0)
        r=float(np.abs(u)@forms['costf'])
        Q=float(u@forms['Af']@u)+(fsqrt(inv)+r)**2
        dis=lam**2+d2*Q/kf
        if dis<0:return float('inf')
        return (-lam+fsqrt(dis))/(2*d2)
    props=[0.]
    for j in range(-6,9):
        props.extend([rscale*2.**j,-rscale*2.**j])
    if h2>0:
        # Continuous Schur optimal lambda, proposals only.
        aq=4*kf*d2+4*kf*kf/h2; bq=-4*kf*h1/h2; cq=h1*h1/h2-h0
        discr=bq*bq-4*aq*cq
        if discr>=0:
            xr=(-bq+fsqrt(discr))/(2*aq)
            props.append((2*kf*xr-h1)/h2)
    p=min(props,key=f)
    scale=max(abs(p)*.7,rscale/8,1e-12)
    try:
        opt=minimize_scalar(f,bounds=(p-scale,p+scale),method='bounded',options={'maxiter':60})
        if np.isfinite(opt.fun):props.append(float(opt.x))
    except (ValueError,OverflowError):pass
    # Exact evaluation of best proposals and zero fallback.
    cand=sorted(set(x for x in props if np.isfinite(x)),key=f)[:5]+[0.]
    out=[]
    for lam0 in cand:
        lam=rat(lam0,10**8)
        beta=[F(1)]+[rat(v) for v in (z0+float(lam)*z1)]+[lam*x for x in w]
        QD=qform(beta,A); QI=qform(beta,C)
        # protected inverse term: ||M^-1/2 c||≤sqrt(uᵀ C u)+sum(|u_i| cost_i).
        assert QI>=0
        penalty=dot(list(map(abs,beta)),residual)
        Q=QD+(root_up(QI)+penalty)**2
        disc=lam*lam+coeff2*Q/k
        if disc<0:
            raise AssertionError('incompatible protected quadratic (negative discriminant)')
        support=(-lam+root_up(disc))/(2*coeff2)
        out.append((support,beta,Q,penalty))
    best=min(out,key=lambda x:x[0])
    # Independent old ball always valid and cannot worsen support.
    ball=eps*root_up(vf)
    if best[0]>ball:return ball,None,None,None
    return best
def load_forms(path):
    f=json.load(open(path))
    receipt=HERE.parent/'fn_history_original_band/band144/result.json'
    rr=json.load(open(receipt))
    assert rr['matrix_sha256']=='bbedee846ab87e34bbe8193697d76069101bdce318b42fd3cdae3d01f4ed54ec'
    A=[list(map(F,x)) for x in f['matrix']]
    C=[list(map(F,x)) for x in f['inverse_gram']]
    assert len(A)==len(C)==9 and all(len(x)==9 for x in A+C)
    assert all(A[i][j]==A[j][i] and C[i][j]==C[j][i] for i in range(9) for j in range(9))
    # Require explicit cost convention supplied by protected forms.
    residual=list(map(F,f['residual_l2_upper']))
    floor=F(f['floor'])
    assert floor>0 and len(residual)==9 and min(residual)>=0
    cost=[e*root_up(1/floor) for e in residual]
    Af=np.array(A,dtype=float); Cf=np.array(C,dtype=float)
    return dict(A=A,C=C,cost=cost,Af=Af,Cf=Cf,H=Af+Cf,costf=np.asarray(cost,dtype=float))
def certify(forms,ratio,step):
    # To show 2*x*y/G > ratio*TU, prove tx+y/t>sqrt(2*ratio*TU*G) for all t in interval.
    # The right side is bounded by upper tangent at G0 via concavity.
    G0=F('.004'); sc=2*ratio*TU
    slope=root_up(sc/G0)/2; offset=root_up(sc*G0)/2
    N=int((tmax-tmin)/step); assert tmin+step*N==tmax
    rows=[]
    for j in range(N+1):
        t=tmin+step*j
        w=[t,a/t,slope,b/t]
        margin_center=-dot(w,center)-c/t-offset
        sup,beta,Q,penalty=source_support(forms,w)
        signed_margin=margin_center-sup
        # Mean value guard over nearest-node cells: |d/dt(tx+y/t)| ≤ x_U+y_U/t_left².
        left=max(tmin,t-step/2); guard=step/2*(xu+yu/(left*left))
        lower=signed_margin-guard
        rows.append(dict(t=str(t),center_margin=float(margin_center),support_upper=float(sup),guard=float(guard),
                         lower=float(lower),lower_exact=str(lower),
                         beta=None if beta is None else [str(v) for v in beta]))
    worst=min(rows,key=lambda v:F(v['lower_exact']))
    return dict(target_ratio=str(ratio),step=str(step),all_nodes=len(rows),minimum_lower=worst['lower'],
                worst_t=worst['t'],passed=F(worst['lower_exact'])>0,rows=rows)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('forms',type=Path,nargs='?')
    ap.add_argument('--preflight',action='store_true')
    ap.add_argument('--ratio',default='.5');ap.add_argument('--step',default='.1')
    ap.add_argument('--out',type=Path,default=HERE/'SIGNED_SUPPORT_GRID_RESULT.json')
    args=ap.parse_args()
    scope=dict(scope='original H=0 fixed true .004 C signed dominance support, not KL share or Gate D',
               source_sha256=hashlib.sha256(source_path.read_bytes()).hexdigest(),alpha=float(a),beta=float(b),constant=float(c),
               x_bounds=[float(xl),float(xu)],y_proxy_bounds=[float(yl),float(yu)],t_range=[float(tmin),float(tmax)],TU=float(TU))
    if args.preflight:
        print(json.dumps(scope,indent=2));return
    assert args.forms is not None
    f=load_forms(args.forms)
    result=certify(f,F(args.ratio),F(args.step))
    out=dict(**scope,forms_sha256=hashlib.sha256(args.forms.read_bytes()).hexdigest(),result=result)
    args.out.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2))
if __name__=='__main__':main()

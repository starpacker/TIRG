"""History increment via entropy against independent records and conditional second-moment matrices."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_hist_cov'))
from joint_price import load,refine,all_inputs,F,root,out
def price(row,sigma,lam,info,k):
    m=F(row['second_lower'])
    b=F(row['fourth'])
    c=F(row['eighth'])
    trace=F(row['trace'])
    hs=F(row['matrix'])
    u=root(c-b*b)/(2*sigma)
    assert u>0 and b+lam<=2*u
    base=b+u*sigma*sigma+(c-b*b)/(4*u)
    x=m-b/(4*k*k)
    assert x>0
    C=1-(2*b+lam)/(4*u)
    assert C>0
    gamma_pair=2*x*x/(1+(b+trace)/lam)-2*hs
    delta=C*gamma_pair/2-lam*info
    assert delta>0
    budget=root(base-delta)
    return budget,dict(k=k,entropy=out(info),lam=out(lam),u=out(u),base=out(base),
                       pair_lower=lower(gamma_pair),delta_lower=lower(delta),matrix_rms=out(budget))
def lower(x):return out(F(x*10**23//1,10**23))
def report():
    sigma=F(load('density_prefix/tail')['sigma'])
    mom=load('density_hist_hs/moments')
    cuts=load('density_prefix_cut/checked')
    data={}
    for cam in 'AB':
        inputs=all_inputs(cam);inputs['x2']=F(load('density_hist_cov/orbit')['rms'])
        rows=mom[cam]
        def norm2(tag):
            row=rows[tag]
            m=F(row['second_lower'])
            return root(F(row['second'])+sigma*root(F(row['fourth'])-m*m))
        inv=inputs['T']/4
        ip=inv*(norm2('minus')+2*root(inputs['B2']))**2
        im=inv*norm2('plus')**2
        P,pos=price(rows['plus'],sigma,F('2.7'),ip,8)
        N,neg=price(rows['minus'],sigma,F('4.6'),im,8)
        assert P<inputs['P'] and N<inputs['N']
        z=refine(**{**inputs,'P':P,'N':N})
        v=F(z['four_JS_rate'])
        total,cut=min((inputs['T']*(v/(1-F(a))+F(t)),a)for a,t in cuts['rates'].items())
        data[cam]=dict(**z,cut=cut,KL=out(total),P=pos,N=neg)
    return data
if __name__=='__main__':
    result=report()
    file=here/'checked.json'
    if '--write'in sys.argv:
        with file.open('x',encoding='ascii')as f:json.dump(result,f,indent=2);f.write('\n')
    else:assert result==json.loads(file.read_bytes())
    print(json.dumps(result,indent=2))

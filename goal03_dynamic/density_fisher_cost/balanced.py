"""Filtration reversal with stationary endpoints. No clipping needed at the physical drift."""
import sys,json
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_hist_combine'))
from compose import m,b,read,fmt,F,ur,curves
T=F(2,125)
def dr(x):return -F(fmt(-x))
def debit(cam,tag):
    s=read('density_hist_static/checked')[cam][tag]
    v=read('density_hist_static/visible')[cam]
    d=F(v[tag]['lower'])
    assert d>0
    v2=d*d/F(v['norm']['upper'])
    w=F(s['signal'])**2/F(s['score2'])
    assert F(s['signal'])>0
    f=F(read('density_hist_scale/scale')[cam][tag]['actual_fourth'])
    a=dr((v2+dr(1/ur(F(5,6)))*w)**2)
    assert 0<F(s['debit'])<=a<f
    return dict(w=str(w),v2=str(v2),charge=str(a),fourth=fmt(f),matrix=fmt(ur(f-a)))
def row(cam,norm,table,width=1024):
    st=read('density_static_lift/checked')[cam]
    S,J,C,c=[F(st[k])for k in ('nonJ_rms','Jv','J2_lower','gradient_charge')]
    Z,L,V,p=[F(norm[k])for k in ('Z','Q2','Q4','P4')]
    M,N=[F(table[t]['matrix'])for t in ('plus','minus')]
    def current(z):
        x=S+z/2
        return min(2*J-C+c+x*x,(x/2+ur(J+x*x/4))**2)
    # The bound is convex as a function of the polynomial fraction.
    def trial(i,w):
        x=ur(T*M/2)*(ur(N)+2*p+w*V)
        d=ur(Z**2*(1-F(i,width)))+(1-w)*L
        now=current(ur(Z**2*F(i+1,width)))
        history=x*x/2+4*x*d/3+d*d
        return now+history,now,history,x,d
    def price(w):
        ((fee,now,h,x,d),i)=max((trial(i,w),i)for i in range(width))
        return dict(alpha=str(w),worst=i,total=fmt(fee),now=fmt(now),history=fmt(h),x=fmt(x),d=fmt(d))
    tests=[price(F(j,2)) for j in range(3)]
    return dict(terms=tests,best=min(tests,key=lambda d:F(d['total'])),width=width)
def result():
    d=read('density_hist_scale/movie')
    old=d['movie']
    n=d['candidates']['norm']
    values={c:{t:debit(c,t)for t in ('plus','minus')} for c in 'AB'}
    fees={c:row(c,n,values[c])for c in 'AB'}
    src=m.read
    def rep(k):
        if k=='density_history_shell/joint':return {'result':fees}
        if k=='density_tail_transport/checked':return curves()
        if k=='density_odd_audit/checked':return {'1':{'alt_A_upper':read('density_lag_lift/checked')['A_upper']}}
        return src(k)
    try:m.read=rep;new=m.total()
    finally:m.read=src
    for c,a in old['camera_KL_nats'].items():
        upper=new['camera_KL_nats'][c]['I_0_ss'][1]
        assert F(a['I_0_ss'][0])<F(upper)<F(a['I_0_ss'][1])
        a['I_0_ss'][1]=upper
        for key,z in [('initial','I_0_start'),('direct','I_h_start')]:
            a[key][1]=m.dec(F(upper)-F(a[z][0]),32)
    old['fees']=new['fees']
    old['prior_ss']=old['ss_contrast']
    old['ss_contrast']=m.ratio(*[list(map(F,old['camera_KL_nats'][c]['I_0_ss']))for c in 'AB'])
    return dict(movie=old,norm=n,matrix=values,rows=fees)
if __name__=='__main__':
    v=result()
    path=here/'balanced.json'
    if path.exists():assert v==json.loads(path.read_bytes())
    print(json.dumps(v,indent=1))

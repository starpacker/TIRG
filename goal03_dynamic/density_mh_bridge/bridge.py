"""Static first-frame obstructions on the unobserved full field only."""
import json,sys,re
from fractions import Fraction as F
from pathlib import Path
from mpmath import iv
from mpmath.libmp import to_rational
here=Path(__file__).resolve().parent
prior=here.parents[1]/'goal03r4_next'
iv.dps=50
R=iv.mpf
sqrt=iv.sqrt
exp=iv.exp
def down(x):return decimal(x,False)
def up(x):return decimal(x,True)
def decimal(x,upper):
    den=10**19
    z=F(*to_rational(x._mpi_[int(upper)]))*den
    a=-(int((-z)//1)) if upper else z//1
    assert a>0
    return str(a//den)+'.'+str(a%den).zfill(19)
def calculate():
    state=json.loads((here.parent/'density_mark_center'/'mass_checked.json').read_bytes())
    sig=R(state['sigma'])
    assert sig<R('.425192')
    b,q,M=R('.824'),R('2.974'),R('.395551')
    rates=(prior/'a_lower/layer/second.txt').read_text(encoding='utf8')
    N=R(re.search(r'early slopes.*? N \[([\d.]+)',rates).group(1))
    assert N<R('.0164591')
    N=R('.0164591')
    even=R('.057347')
    assert R(re.search(r'individual maxima q r rho ([\d.]+)',rates).group(1))<even
    odd=N+sqrt((1-R('.03137')/2)**2*R('.037867')+(1-R('.03137')/2)*R('.006400')/3+R('.004260')/36)
    TV=R('4.72e-12')
    nums=(prior/'dynamic_review/prefix.tsv').read_text().splitlines()[1].split()
    assert int(nums[0])==48 and R(nums[2])/10**18<TV
    cutoff=R(16)
    # nu_MH and nu_SDE against the same stationary law.
    mH=odd*sqrt(M)+2*cutoff*TV
    h2=M+even*sqrt(3*M)+cutoff**2*TV
    drift=(1-exp(-R('.048')))*R('.02')*sqrt(R(5)/3)*123
    s2=(sqrt(M)+drift)**2
    tail=exp(b+1/(2*q)-cutoff)*(1+sig*sqrt(exp(1/q)-1))
    mu1=b-sig/sqrt(q)-tail
    mu2=b*b+1/q+sig*sqrt(4*b*b/q+2/q**2)
    def forward(t,m):
        t=R(t)
        den=exp(-t*b+t*t/(2*q))*(1+sig*sqrt(exp(t*t/q)-1))+exp(-t*cutoff)
        return -t*m-iv.log(den)
    def backward_H(t):
        t=R(t)
        y=M*(exp(2*t*t)-1)/2
        den=1+M*(exp(t*t/2)-1)+(odd+even)*sqrt(y)+TV*exp(t*cutoff)
        return t*mu1-iv.log(den)
    result=dict(sigma=up(sig),odd=up(odd),stationary_clip_lower=down(mu1),stationary_clip_second_upper=up(mu2))
    for law,m,c,t in [('MH',mH,h2,'1.252'),('SDE',drift,s2,'1.218')]:
        assert mu1>m>0
        result[law]=dict(clip_mean_upper=up(m),clip_second_upper=up(c),forward_KL_lower=down(forward(t,m)),
                         common_background_sum_lower=down((mu1-m)**2/(2*(mu2+c))))
    result['MH']['reverse_KL_lower']=down(backward_H('.73'))
    assert forward('1.252',mH)>R('.29662') and forward('1.218',drift)>R('.27880')
    # Arithmetic sensitivity, keeping the displayed history and cut unchanged.
    history=json.loads((here.parent/'density_hist_combine/movie.json').read_bytes())['movie']['fees']
    for arm in ('A','B'):
        v=history[arm]; fee=R(v['KL_upper']); now=R(v['best']['now'])
        total=R(v['four_JS_rate']); main=R(v['main'])
        assert abs(main+R(v['tail'])-fee)<R('1e-20')
        delta=main*now/total
        result[arm+'_diagnostic']=dict(removed=up(delta),removed_fraction=up(delta/fee),
                                       arithmetic_remainder=up(fee-delta))
    return result
if __name__=='__main__':
    assert __debug__
    receipt=calculate()
    p=here/'checked.json'
    if '--store'in sys.argv:
        with p.open('x')as f:json.dump(receipt,f,indent=2);f.write('\n')
    else:assert receipt==json.loads(p.read_bytes())
    print(receipt)

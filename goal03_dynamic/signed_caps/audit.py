"""An independent check of all displacements, all cap values and the final subtotal."""
from pathlib import Path
import json
from fractions import Fraction as F
from math import ceil, factorial
here=Path(__file__).resolve().parent
data=lambda name:json.loads((here.parent/(name+'.json')).read_bytes())
assert __debug__
def root(x,p):
    if not x:return F()
    a=int(float(x)**(1/p)*10**12)+1
    while F(a,10**12)**p<x:a+=1
    assert F(a,10**12)**p>=x
    return F(a,10**12)
def peak(d,line):
    # The supremum branch x=0 and a weighted AM-GM proof on u=v^15.
    j=F('2.974')
    k=F('.24')
    m=F('.33624')
    b=F('9.5')
    cp,cr=map(F,(line['cp'],line['cr']))
    w=F(line.get('w','1'))
    f=root(27*d/(256*cp),3)
    g=root(3125*d/(46656*cr*j**6),5)
    # Use a threshold strictly before the switch to the second polynomial.
    v=F('1.14') if w==1 else F('1.16')
    assert d*v**30<=2*b*w*j
    assert f/3/v**40+F('.9')*g/v**6<m/j-d/(4*w*j*j)
    k2=b/j-k
    x=1.08
    for _ in range(115):
        x=((float(f)/3*x**20+.9*float(g)*x**54+.5*float(k2)*x**30)/float(m/j))**(1/60)
    z=F(ceil(x*10**9),10**9)
    while f/3/z**40+F('.9')*g/z**6+k2/2/z**30>m/j:z+=F(1,10**9)
    return max(d*(2*f/3*z**20+g/10*z**54+k2/2*z**30),d*d/(64*cp*k*k))

def run():
    import numpy as np
    table=data('signed_caps/checked')
    o=table['ordinary']
    B=359
    margins=[]
    assert F(o['p'])==F(19,5) and F(o['a'])==F(4,25)
    # For each t interval, the largest price is on the right.
    # Use the conjugate at a rational power point on the left.
    N=4096
    for i in range(N):
        l=F(4*N+21*i,25*N)
        u=l+F(21,25*N)
        v=F(round(float(1-l)**(1/14)*10**7),10**7)
        assert 0<=v<=1
        margin=B*(F(5,19)*(1-v**19)-(1-l)*(1-v**5))-peak(u-F(4,25),o)
        margins.append(margin-(F(1,500) if u==1 else 0))
    assert min(margins)>0
    # Re-read each protected point. Bound sum of logarithms with 4 terms + geometric tail.
    a=np.concatenate([np.load(here.parents[1]/'goal03r16/raw'/f'part{i:02d}.npz')['y'][:,0] for i in range(32)])
    assert len(a)==320000 and (a>=0).all() and max(a)<1
    grid=1<<48
    x=[int(v) for v in np.ceil(a*grid)]
    moments=[F(sum(z**i for z in x),grid**i) for i in range(1,6)]
    def upper(C,p=F(1)):
        z=sum(v/((i+1)*C**(i+1)) for i,v in enumerate(moments[:4]))
        z+=moments[4]/(5*C**4*(C-1))
        t=(p*z+7)/len(a)
        return C*t*(1-t/2+t**2/6)/p
    def debit(row):
        return F(row['cp'])*F('.004551')+F(row['cr'])*F('.000061')+F(row.get('w','1'))*F('.000029545')
    projs=data('zero_bridge/physical')
    cut=F(projs['Y_and_powers_lower'])-F(data('free_mean/account')['six_zero_dynamic_upper'])
    cut+=F(data('a_tri/joint')['contribution'][0])/10**6
    def check(s):
        return cut+F(projs['curvature_fraction_retained'])*F('.001188')*(F('.02248327614')-s)
    result={'original':check((upper(B,F(19,5))+debit(o))*25/21)}
    for name,row in table['additional'].items():
        C=int(name)
        assert peak(F(1),row)<C
        result[name]=check(upper(C)+debit(row))
    for name,v in result.items():
        assert v>0
    assert result['original']>F('2.1e-8') and result['72']>F('2.53e-6')
    return dict(cells=N,positive=True,lower_1e_15={k:int(x*10**15) for k,x in result.items()})
if __name__=='__main__':print(json.dumps(run(),indent=1))

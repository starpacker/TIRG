"""Three certified choices of the observable. Input consists of gain-corrected complex readings.
Numerical evaluation is illustrative. The risk statement concerns the exact real rule.
No simulation or access to data by this module.
"""
from fractions import Fraction as F
from math import exp,expm1,fsum,sqrt,asinh,isfinite
from pathlib import Path
from functools import cache
import json
table=json.loads(Path(__file__).with_name('restarts.json').read_bytes())
@cache
def weights(law):
    if law=='I_h_start':
        a=[1-F('.000975')*(q+F('1.67')) for q in (10,19,46)]
        t=[a[i]**4-(a[i-1]*a[(i+1)%3])**4 for i in range(3)]
        w=[F('-.115'),(F('.92')*t[2]+F('.115')*t[0])/t[1],F('-.92')]
        assert sum(x*y for x,y in zip(t,w))==0
        return tuple(map(float,w))
    if law!='I_0_ss':raise ValueError('No certified continuous-start observable here')
    result=[]
    for k,w in zip((9,18,45),(-.115,-.195,-.92)):
        a=k+3
        b=81-a
        result.append(w*.004*(b-a)/(exp(-.004*a)*-expm1(-.004*(b-a))))
    return tuple(result)

def observed(Y,sensor,law):
    if len(Y)!=5 or any(len(frame)!=3 for frame in Y):
        raise ValueError('Expected five frames of three complex readings')
    if sensor=='A' and law=='I_h_start':
        return min(abs(Y[0][0])**2,6)-min(abs(Y[4][0])**2,6)
    if sensor!='B':raise ValueError('No certificate for this camera and initial law')
    w=weights(law)
    def edge(x,y):
        return fsum(w[i]*(x[j]*x[k]*y[i]-y[j]*y[k]*x[i]).real
                    for i,j,k in ((0,1,2),(1,2,0),(2,0,1)))
    o=fsum(edge(x,y) for x,y in zip(Y,Y[1:]))/4
    if law=='I_h_start':o=min(.48,max(-.48,o))
    return o

def forward_probability(values,sensor,law):
    """Probability assigned to deciding forward by the randomized test, not a posterior."""
    t=table[sensor][law]
    if t['sufficient_score'] is None:raise ValueError('Missing certified first moment')
    a=float(t['mean_lower'])
    b=float(t['second_upper'])
    c=a/sqrt(b*(b-a*a))
    s=fsum(asinh(c*x) for x in values)
    if not isfinite(s):raise ValueError('Non-finite score')
    q=exp(-2*abs(s))
    return (1 if s>=0 else q)/(1+q)
if __name__=='__main__':
    # Fixed algebraic inputs only. Reversal, coefficient checks and clipping.
    Y=[[(1+r-2*j+1j*(j*r-2))/16 for j in range(3)] for r in range(5)]
    for s,l in [('A','I_h_start'),('B','I_h_start'),('B','I_0_ss')]:
        z=observed(Y,s,l)
        assert z and abs(z+observed(Y[::-1],s,l))<1e-14
        assert abs(forward_probability([z],s,l)+forward_probability([-z],s,l)-1)<1e-14
    assert observed([[10,0,0]]+[[0,0,0]]*4,'A','I_h_start')==6
    for k,w,b in zip((9,18,45),weights('I_0_ss'),(-.115,-.195,-.92)):
        assert abs(w*(exp(-.004*(k+3))-exp(-.004*(78-k)))/(.004*(75-2*k))-b)<1e-14
    print('Three reversal checks, both B weight systems and A clipping OK')

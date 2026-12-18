"""Uniform positive support for the signed single-field correction."""
from mpmath import iv
R=iv.mpf
def verify(verbose=True):
    iv.dps=40
    p=R('2.3')
    b=p-1/(4*R('.13'))
    # z<=0 and z>=0 prices for D(u+z,u)−b z², u≥.25
    x=R('3.64');y=R('3.65')
    positive=(R('.25')+y)*iv.log(1+4*y)-y-b*x*x
    negative=1/(4*b)
    assert 0<b and iv.log(1+4*x)>2*b*x and iv.log(1+4*y)<2*b*y
    cap=iv.exp(R('.54'))*R('1.014272')*max(positive.b,negative.b)
    assert cap<R('3.7')
    err=2*p*(128-12)-iv.log(128*R(4))-R('26.5')
    assert err>0
    if verbose:
        print('positive, negative, cap, root margin',positive.b,negative.b,cap.b,err.a)
if __name__=='__main__':verify()


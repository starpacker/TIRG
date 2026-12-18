"""All-center cover for the entropy potential and the time-dependent charges."""
from mpmath import iv
iv.dps=42
R=iv.mpf
def check():
    a,b=R('.008'),R('.00175')
    cap=R(10)
    assert R('.4119')<3*iv.log(3)/8
    alpha=1-(1-a)**16
    beta=b*alpha/a
    assert alpha+beta<1 and 12*iv.log(2)<R('8.32')
    assert iv.exp(R('.54'))<R('1.72')
    # In the four-label trial every terminal prior log-density row is bounded.
    s=(24+iv.log(12)+beta*iv.log(4))/(1+beta)
    assert iv.log(512)-2*R('2.2')*(128-12)+s<0
    def f(t,u):
        d=(R('.44')*u**3+R('7.5')+cap)**2/4000
        j=(R('.44')*u**3+R(15))**2/4000
        l=max(R('.035'),d)+a*d/2+(beta+b/2)*j
        g=(R('8.32')+beta)*12+R('8.32')**2/(4*R('2.2'))
        return iv.exp(R('.3')*u*u-t**4/24)*(16*l*(9+15*l)+g)+8*R('1.72')
    assert R(12)+R('.6')*36-6**4/R(6)<0
    v=max(f(R(i)/500,R(i+1)/500).b for i in range(3000))
    print('potential weights, max row',alpha.b,beta.b,v)
    assert v<233
if __name__=='__main__':check()

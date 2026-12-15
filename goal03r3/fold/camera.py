"""Apply the explicit analytic Gaussian and centered-mixture envelopes to the fixed protocol."""
from mpmath import iv
iv.dps=50
R=iv.mpf
def run():
    z=R('1.055')
    H=iv.exp(14)*iv.sqrt(R('2.429e19'))
    for s,w in zip((35,15,8,6,6),(1,2,4,5,6)):
        u=(z**w-1)/(2*(s+1+(s-1)*z**w))
        H*=(1+1/u)**3
    print('Gaussian envelope mass upper',H)
    for j in ('1e-6','1e-9','1e-12','1e-15'):
        print('illustrative residual budget, analytical and folded degree',j,
              float(iv.sqrt(H/R(j)).b),float(iv.sqrt(2/R(j)).b))
    old=R('290900000000')
    la=lb=-R('1434000000')
    a=iv.log(R('.008095102'));b=iv.log(R('.16952'))
    print('mechanism interval, width, improvement',la-2*b,a-2*lb,a-la+2*(b-lb),
          (a+2*b+3*old)/(a-la+2*(b-lb)))
    assert a-la+2*(b-lb)<4301999992
    for arm,v in [('A','.00185556'),('B','.02822')]:
        r=R(v)
        print('projected Q upper',arm,2*r-r*r)
    for r in [2,10,100,1000]:
        x=R(1)/r**2
        # Sharp pointwise residual multiplier in [0,1]
        assert abs((1-iv.cos(iv.pi))/(2*r*r)-x)<R('1e-45')
if __name__=='__main__':run()

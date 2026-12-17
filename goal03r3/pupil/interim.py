"""Fixed first look. No forward error or second-look input is substituted here."""
from endpoint import run,F,sqrtupper,check
if __name__=='__main__':
    e,o,v=run([256],[256])
    assert e<F('7.872920') and o<F('1.190945') and v<F('-9.166896')
    U=-v-F('.106401')
    assert U>0
    left=64*(check.ms[0]*e+check.ms[1]*o)
    limit=U**2/left
    print('coefficient, min numerator and sufficient weighted squared RMS threshold',float(left),float(U),float(limit))
    print('dimensionless weighted sum is k0*(r0+5.126e-6)^2+k1*(r1+6.847e-6)^2')
    print('This tests the sign only. The r0,r1 confidence bounds are separate inputs.')
    print('duration matrix',check.ks,check.ms)

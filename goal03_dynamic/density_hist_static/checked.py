"""Check the path deficit and combine with the displacement of the visible mean."""
from score import *
def one(cam,s,prior):
    tag='plus' if s==1 else 'minus'
    b=fields(cam,s,9,9,'hid')
    w=(F(1),F('1.33'),F('1.62')) if s==1 else (F(1),F('1.54'),F('3.24'))
    for n,k in enumerate(obs(cam)):
        for i in b[k]:
            assert i not in b and diff(k,i)not in b and K[i]>=9 and K[diff(k,i)]>=9
            b[k][i]*=w[n%3]
    for k in b:
        for i in b[k]:
            assert b[k][i]==b[neg(k)][neg(i)]==b[k][diff(k,i)]
    m,e,T=data(cam,s,b)
    p=sq((1+sigma**2)*F(5,6)*e)
    z=solve(T,prior['trace']['trial'] if prior else None)
    gain=F(5,6)*F(z['lower'])-p
    assert gain>0
    rate=F(7,5)
    J0,D1,J2,H,V=score(cam,s,b,rate)
    vd=json.loads((work/'visible.json').read_bytes())[cam][tag]
    cap=F(vd['actual_fourth'])
    top=F(read('density_hist_band/checked')[cam][tag]['actual_fourth'])
    assert top<=cap
    cut=sq(top)/32 if s==1 else F()
    h=gain/sq(V)-cut
    assert h>0
    v=sq(F(vd['debit']),False)
    d=(v+sq(F(6,5),False)*h*h)**2
    return dict(trace=z,gamma=fmt(m),deviator2=fmt(e),spread=fmt(p),signal=fmt(gain,False),
                rate=str(rate),noise=fmt(J0),nonlinear=fmt(D1),swap=fmt(J2),hessian=fmt(H),score2=fmt(V),
                cap=fmt(cut),off_axis=fmt(h*h,False),mean2=fmt(v,False),debit=fmt(d,False),
                actual_fourth=fmt(top),matrix_rms=fmt(sq(top-d)))
if __name__=='__main__':
    fn=work/'checked.json'
    old=json.loads(fn.read_bytes())if fn.exists()else {}
    out={}
    for cam in 'AB':
        out[cam]={}
        for s,tag in ((1,'plus'),(-1,'minus')):
            d=one(cam,s,old.get(cam,{}).get(tag))
            print(cam,tag,d['debit'],d['matrix_rms'],flush=True)
            out[cam][tag]=d
    if old:assert old==out
    elif '--save'in sys.argv:
        with fn.open('x')as f:json.dump(out,f,indent=1);f.write('\n')

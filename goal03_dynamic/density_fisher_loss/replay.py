"""One native pass. Compare floating diagnostics and two independent exact visible norms."""
from pressure import *
from offset import calc
def load(name):return json.loads((here/(name+'.json')).read_bytes())
def main():
    receipt=load('pilot')
    old=load('../density_hist_hs/moments')
    with engine()as dll:
        for i,v in enumerate(receipt):
            cam,s=v['cam'],v['s']
            a,R=forward(cam,s,dll)
            for k,y in v.items():
                if k!='cam':assert np.allclose(a[k],y,rtol=2e-12,atol=2e-14)
            px=cost(R,.425 if s==1 else .575,False,s)[1]
            assert abs(px-float(old[cam]['plus'if s==1 else'minus']['matrix']))<1e-12
            assert abs(sum(k[0] for k in plan(cam,s).values())+float(gm1())*(.425 if s==1 else .575)**2-float(old[cam]['plus'if s==1 else'minus']['second']))<1e-11
            if cam=='A':
                d=load('baseline')[cam+str(s)]
                for tag,freeze in [('nonzero',True),('all',False)]:
                    for row in d[tag]:assert np.allclose(cost(R,row[0],freeze,s),row,rtol=2e-10)
                for x,y in zip(calc(R),load('offset')[str(s)],strict=True):
                    assert x[:3]==y[:3]and np.allclose(x[3:],y[3:],rtol=2e-9)
                for x,y in zip(setup(R),load('path')[str(s)],strict=True):
                    assert np.allclose(x['screen'][0],y['screen'][0],rtol=.0001)
            print(cam,s,'OK',flush=True)
def gm1():return sum(2/q[modes[k]]for k in 'adc')
if __name__=='__main__':
    assert __debug__
    main()

"""Two independent Gaussian checks of endpoint-weighted Fisher identity. No paths."""
from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_fisher_id'))
from gaussian import mp,tr,ric,dec
def run():
    p=json.loads((here.parent/'density_fisher_id/gaussian.json').read_bytes())
    Q=mp.matrix(p['Q']);J=mp.matrix(p['J20'])/20
    I=mp.eye(5);Id=mp.eye(3)
    S=Q**-1;P=Q[2:,2:]**-1
    H=mp.matrix([[1,2,-3,1,4],[0,2,4,1,3],[-1,-9,1,-3,1]])/5
    H=H.T*H+mp.eye(5)/3
    mean=mp.mpf(1)/5+tr(H*S)
    z=mp.zeros(3)
    out=[];error=mp.mpf(0)
    for sign in (1,-1):
        B=(-I+sign*J)*Q;L=(-I-sign*J)*Q
        C=B[:2,2:];D=L[:2,2:]
        A=B[2:,2:];R=L[2:,2:]
        G=D.T*D;T=H[2:,2:]
        V=tr(C*P*C.T)
        Vw=mean*V+2*tr(T*P*(C.T*C)*P)
        W=L.T*H+H*L
        for t0 in ('.0001','.004','.016','.1','1'):
            t=mp.mpf(t0)
            # Gaussian shift information and entropy direct from forward experiment.
            K=ric(A.T,C.T*C/2,2*Id,z,t)
            fisher=mean*tr(K)
            def info(t):
                k=ric(A.T,C.T*C/2,2*Id,z,t)
                r=(P**-1+k)**-1
                return mean*mp.log(mp.det(P)/mp.det(r))/2+tr(T*(P-r))
            deriv=mp.diff(info,t)
            # Independent posterior under the reversed experiment.
            N=P-ric(R,2*Id,G/2,P,t)
            link=tr(W[2:,2:]*N)
            loss=-mean*tr(G*N)+2*tr(T*(N*G*N-P*G*N-N*G*P))
            slope=2*tr(H[:2,2:]*N*D.T)
            final=Vw/4+link+loss/4-slope-deriv
            error=max(error,abs(final-fisher))
            out.append(dict(sign=sign,t=t0,direct=dec(fisher),dual=dec(final),Iprime=dec(deriv),
                            shift=dec(link),history=dec(loss/4),Yderivative=dec(-slope)))
    assert error<mp.mpf('1e-60')
    assert any(abs(mp.mpf(r['Yderivative']))>mp.mpf('.001')for r in out)
    return dict(rows=out,residual_below='1e-60')
if __name__=='__main__':
    assert __debug__
    p=here/'weighted.json'
    v=run()
    if '--store'in sys.argv:
        with p.open('x')as fp:json.dump(v,fp,indent=1);fp.write('\n')
    else:assert v==json.loads(p.read_bytes())
    print('two directions,',len(v['rows']),'checks, max residual <',v['residual_below'])

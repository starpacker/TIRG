"""Check all transfer prices conditional on the 214/273/306/338 ceilings.
The former 053 event cannot certify those ceilings. Use gibbs_fix's new event.
"""
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'visible'/'shift'))
sys.path.insert(0,str(root/'adjoint'))
import transfer as T
from mpmath import iv
iv.dps=45
R=iv.mpf
def transfer():
    assert T.fhigh()<R('.379824')
    print('static p-prime',T.fhigh().b,flush=True)
    for d,u in zip(('.7','.8','.9','1','1.3','1.7','2'),(66537,43254,29250,20328,7567,2563,1938)):
        v=T.quote(d)
        print('D, transfer',d,v.b,flush=True)
        assert v<R(u)/10**9
    import power_tv
    a,b=power_tv.totalvariation()
    print('coupling to caps at 48 and 64',a.b,b.b,flush=True)
    assert b<R('3.26155e-8')
    assert not set(sys.modules).intersection({'law','calendar_bound','project','replay'})
if __name__=='__main__':transfer()

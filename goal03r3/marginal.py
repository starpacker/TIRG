"""Combine certified prices in separate interpreters. No integration, no trajectories.

    python -B -X utf8 goal03r3/marginal.py

The 'demo' mode is deliberately distinct from the production path: it uses
hypothetical inputs and only the first, previously frozen look at pupil.
"""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
import sys,os,subprocess,json
from mpmath import iv
from mpmath.libmp import to_rational
root=Path(__file__).resolve().parent
os.environ.update(PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
iv.dps=44
R=iv.mpf
getcontext().prec=60
def rr(x):
    x=F(x)
    return R(x.numerator)/x.denominator
def end(x,i=1):
    if not hasattr(x,'_mpi_'):return F(x)
    return F(*to_rational(x._mpi_[i]))
def addpath(s):sys.path.insert(0,str(root/s))
def component(part,args):
    test=part.endswith('_demo')
    part=part.removesuffix('_demo')
    if part=='t4':
        assert not args and not test
        addpath('weakdual')
        import certificate
        import receipt
        receipt.sources()
        receipt.risk()
        addpath('pupil/audit')
        from heat_profile import certify
        import m_shift
        certify()
        assert (root/'weakdual/supplement.npz').is_file()
        o,e=m_shift.joint()
        return dict(even=e,odd=o)
    e,o,*values=map(F,args)
    assert e>=0 and o>=0
    if part=='power':
        addpath('adjoint')
        addpath('pupil/audit')
        import centered
        return dict(second=end(centered.price(e,o)))
    if part=='back':
        addpath('pupil')
        import endpoint
        levels=[256] if test else [256,512]
        addpath('pupil/audit')
        import symmetric,heat_profile
        endpoint.audits()
        heat_profile.certify()
        import numpy as np
        if not test:
            with np.load(root/'pupil/tails_256.npz') as a,np.load(root/'pupil/tails_512.npz') as b:
                assert np.array_equal(a['sha'],b['sha'][:256])
                assert (b['top']>=a['top']).all()
        back=symmetric.back(levels,levels)
        mu,_,_=endpoint.endpoint(e,o,back)
        return dict(mean=mu,even2=back[0],odd2=back[1],signed=back[2])
    if part=='bridge':
        addpath('weighted')
        import terminal
        base=end(terminal.primary(),0)
        assert base>=F('.002493723')
        addpath('weakdual/spectrum')
        import reverse
        stop=end(reverse.price(e,o,base=base),0)
        print('trial, bridge',float(base),float(stop),flush=True)
        return dict(stop=max(stop,F('.0004406207')),trial=base)
    if part=='triple':
        stop,=values
        addpath('increment/low')
        import refined
        mu,m,kl=refined.price(rr(stop))
        return dict(mean=end(mu,0)/250,second=end(m),kl=end(kl,0))
    if part=='orbit':
        addpath('visible/profile')
        import sample,range_price,joint_error
        sample.verify()
        z=range_price.bound()
        if test:
            stat=R('.019')
            print('DEMO ONLY: assumed upper ET/Z',stat)
        else:
            import numpy as np
            with np.load(root/'visible/profile/joint_512.npz') as a, np.load(root/'visible/profile/joint_1024.npz') as b:
                assert all(np.array_equal(a[k],b[k][:512]) for k in a.files)
            stat=rr(min(sample.cost(n) for n in sample.levels))/z
        assert stat>0
        start=stat+iv.exp(-15)
        raw=(start+joint_error.storage(e,o)).b
        addpath('weakdual/orbit_flow')
        import rebate
        first=rebate.adjustment(0)
        q=F(4,55)
        one=(start+first+joint_error.storage(e,o,q)).b
        rows=[raw,one]
        if not test or (root/'weakdual/orbit_flow/second.npz').is_file():
            other=rebate.extra_adjustment(raw,0)
            both=(start+first+other+joint_error.storage(e,o,q+F(4,48))).b
            rows.append(both)
        loss=min(rows)
        print('joint prices',*[float(x) for x in rows])
        assert loss>0
        tv=R('3.26155e-8')
        cap=loss/12+tv*(1+iv.log(2/tv))
        return dict(unprojected=end(raw),orientation=end(one),joint=end(loss),kappa=end(cap))
    if part=='relief':
        J,=values
        addpath('relief')
        import paired
        return paired.from_rms(e,o,J)
    if part=='common':
        kappa,=values
        addpath('visible/common')
        import functional
        a,j,d,b=functional.quote(e*10**9,o*10**9,kappa)
        return dict(upper_a=end(a),upper_b=end(b),js=end(j),even=end(d))
    if part=='even':
        kappa,=values
        addpath('visible/ashen')
        import prefixed
        a,j,d,b=prefixed.quote(e*10**9,o*10**9,kappa)
        return dict(upper_a=end(a),upper_b=end(b),js=end(j),even=end(d))
    raise KeyError(part)
def call(part,*args):
    raw=subprocess.check_output([sys.executable,'-X','utf8','-B','-u',str(Path(__file__).resolve()),part,*map(str,args)])
    s=raw.decode('utf-8').replace('\r','').strip().splitlines()
    assert s[-1].startswith('receipt ')
    print('\n'.join(s[:-1]),flush=True)
    result={k:F(v) for k,v in json.loads(s[-1][8:]).items()}
    print('component',part,{k:float(v) for k,v in result.items()},flush=True)
    return result
def calc(test=False):
    if test:
        print('SENSITIVITY ONLY. The operator errors and profile static price are hypothetical.')
        t4={'even':F('.00015'),'odd':F('.00026')}
    else:t4=call('t4')
    eo=t4['even'],t4['odd']
    suffix='_demo' if test else ''
    stop=call('bridge',*eo)
    triple=call('triple',*eo,stop['stop'])
    power=call('power',*eo)
    back=call('back'+suffix,*eo)
    orbit=call('orbit'+suffix,*eo)
    even=call('even',*eo,orbit['kappa'])
    earlier=even
    common={} if test else call('common',*eo,orbit['kappa'])
    if common:even={key:min(earlier[key],common[key]) for key in earlier}
    tails=call('relief',*eo,even['js']+orbit['kappa'])
    a2=power['second']
    b2=triple['second']
    a0=back['mean']
    b0=triple['mean']
    assert min(a0,b0,a2,b2)>0
    assert a0*F('2.36')<a2 and b0*F('.48')<b2
    al=2*a0*a0/a2
    bl=2*b0*b0/b2
    assert bl>=triple['kl']
    ah=min(even['upper_a'],F('.007767248'))
    bh=min(tails['upper_b'],even['upper_b'],F('.058685469'))
    assert al<ah and bl<bh
    def Qcap(J):
        # JS >= Q/2 + Q^2/12 + Q^3/30, by Jensen on the even series.
        x,y=F(0),F(1)
        for k in range(60):
            mid=(x+y)/2
            if mid/2+mid**2/12+mid**3/30>J:y=mid
            else:x=mid
        return y
    qa=Qcap(even['js'])
    qb=Qcap(even['js']+orbit['kappa'])
    assert qa>al/2 and qb>bl/2
    def dec(x):return D(x.numerator)/D(x.denominator)
    l=dec(al).ln()-2*dec(bh).ln()
    h=dec(ah).ln()-2*dec(bl).ln()
    print('DEMO' if test else 'WITHDRAWN historical calculation only')
    print('A and B',*map(float,(al,ah,bl,bh)))
    print('R',l,h,h-l)
    return dict(demo=test,t4=t4,orbit=orbit,upper=even,prior=earlier,common=common,tails=tails,bridge=stop,triple=triple,power=power,back=back,
                kl={'al':al,'ah':ah,'bl':bl,'bh':bh},
                residual={'qa':qa,'qb':qb,'a':qa-al/2,'b':qb-bl/2})
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]!='demo':
        d=component(sys.argv[1],sys.argv[2:])
        print('receipt '+json.dumps({k:str(v) for k,v in d.items()}))
    else:
        assert len(sys.argv)<=2
        print('HISTORICAL ONLY. Source 053 invalidated, see gibbs_fix/ISSUE.md')
        result=calc(len(sys.argv)==2)
        print(json.dumps(result,default=str))

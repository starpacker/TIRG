"""Development-only audit. All outputs are prior to any new estimates."""
from pathlib import Path
import json,sys,hashlib,subprocess,zipfile,io,math,numpy as np
from decimal import Decimal as D,getcontext
from fractions import Fraction as F
root=Path(__file__).resolve().parents[1]
baseline='7f0f645a7749b32989dc07e8d9a00e0b43e64b87'
pkg=root/'archive/TIRG_Phase03_Fixed_Drive_Closeout.zip'
def digest(s):return hashlib.sha256(s).hexdigest()
def freeze():
    z=zipfile.ZipFile(pkg)
    k='refresh_audit/direction_bridge/'
    rows=z.read(k+'SPLIT_FIELD_SHA256').decode().splitlines()
    assert len(rows)==23
    for t in rows:
        d,n=t.split()
        assert digest(z.read(n))==d,n
    assert z.read(k+'SPLIT_CLOSEOUT.md').decode().replace('\r','')==(root/'out/SPLIT_CLOSEOUT.md').read_text('utf8')
    cfg=json.loads(z.read('CONFIG_PARITY_LONG_BURN_FOLLOWUP.json'))
    assert (cfg['dt'],cfg['frames'],cfg['frame_stride_steps'],cfg['half_burn_steps'])==(.001,5,4,48)
    assert cfg['r']==cfg['u']==1 and cfg['integer_radius']==3 and not cfg['confirmation_opened']
    audit=json.loads(z.read(k+'SPLIT_FIELD.json'))
    assert audit['controls']['zero_drive_max_score']==0
    field=[]
    for x in audit['out']:
        expected=(x['nominal_se']/x['baseline_nominal_se'])*math.sqrt(x['eval_count']/x['base_eval'])
        assert abs(x['adjusted_SE_ratio']-expected)<2e-14 and x['base_eval']==224
        field.append([x['seed'],x['eval_count'],expected])
    a=np.load(root/'out/steady/anchor.npz')
    b=np.load(io.BytesIO(z.read('refresh_audit/projected_tree/FROZEN.npz')))
    assert a['y'].shape==a['films'].shape==(8,5,3)
    assert np.allclose(a['var'],b['camera_var'],rtol=0,atol=2e-18)
    assert np.isfinite(a['y']).all()
    return dict(package=digest(pkg.read_bytes()),files_checked=len(rows),camera_noise=a['var'].tolist(),
                prior_dev=digest(a['y'].tobytes()),split_se_diagnostics=field)
def contrast(a,b,A,B):
    assert 0<a<=A and 0<b<=B
    l=a.ln()-2*B.ln()
    h=A.ln()-2*b.ln()
    w=(A/a).ln()+2*(B/b).ln()
    assert abs(w-(h-l))<D('1e-52')
    unit=D(10).ln()
    # Equal-spacing five-point OLS is a design illustration only.
    grid=[D(i)/4*unit for i in range(5)]
    x=[z-unit/2 for z in grid]
    weights=[z/sum(q*q for q in x) for z in x]
    assert abs(sum(weights))<D('1e-50') and abs(sum(u*v for u,v in zip(weights,x))-1)<D('1e-50')
    return dict(ln_low=str(l),ln_high=str(h),width=str(w),log_A=str((A/a).ln()),log_B=str((B/b).ln()),
        example_one_decade_endpoint_halfwidth=str(w/unit),example_equal_log_five_OLS_halfwidth=str(w*sum(map(abs,weights))/2),
        diagnostic_factor_needed={x:str(((w-D(x))/3).exp()) for x in ['10','3','1','.38']})
def base():
    getcontext().prec=58
    r=root/'goal03r3'
    x=json.loads((r/'CERTIFICATE.json').read_text('utf8'),parse_float=D)
    assert not x['gate_D_passed'] and not x['reopen'] and not x['held_out_access']
    a,b=(x['conditional_population_intervals'][arm] for arm in 'AB')
    assert sum(x['joint_risks'].values())==D('.009483848')
    assert [a['lower'],b['lower'],a['upper'],b['upper']]==list(map(D,['1.617033e-8','2.1169334223e-5','.0029677592','.0092640804']))
    budget=contrast(a['lower'],b['lower'],a['upper'],b['upper'])
    assert D(budget['width'])<x['contrast']['width_upper']==D('24.28283217')
    # Bound the transfer in the other direction by I +/- the two asymmetric charges.
    out={}
    for k,v in zip('AB',(a,b)):
        out[k]=[str(v['lower']-D('1.8e-16')),str(v['upper']+D('1.1e-19'))]
    return dict(base=baseline,status='INCONCLUSIVE',receipt=digest((r/'CERTIFICATE.json').read_bytes().replace(b'\r\n',b'\n')),development=freeze(),
                conditional_failure_union=str(x['discrete_failure_union_upper']),inherited_J_only=out,baseline_contrast=budget)
if __name__=='__main__':
    assert __debug__
    d=base()
    if '--hashes' in sys.argv:
        for source in ('TIRG_ROADMAP.md','pages/08.md','out/SPLIT_CLOSEOUT.md','goal03r3/CERTIFICATE.json'):
            raw=subprocess.check_output(['git','show',baseline+':'+source],cwd=root)
            assert raw.replace(b'\r\n',b'\n')==(root/source).read_bytes().replace(b'\r\n',b'\n')
    if '--verify' in sys.argv:
        assert d==json.loads(Path(__file__).with_name('baseline.json').read_text('utf8'))
        print('matched development audit and prior width',d['baseline_contrast']['width'])
    else:print(json.dumps(d,indent=2))

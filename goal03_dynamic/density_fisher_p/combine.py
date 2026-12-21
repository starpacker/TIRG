"""Joint stationary upper prices. The visible linear subtraction applies only to histories."""
from qblocks import F,up,fmt,here,read,json,sys
import audit
sys.path.insert(0,str(here.parent/'density_fisher_cost'))
import balanced as b
def norms():
    n=read('history_shell/joint')['norm'].copy()
    p=F(read('fisher_p/adjust')['best'])
    x=F(read('fisher_p/qblocks')['best'])
    q=x+up(up(F(1,3)))*up(F(1,2))*F(n['P8'])*F(n['K8'])
    assert 0<p<F(n['P4']) and 0<q<F(n['Q4'])
    return dict(n,P4=fmt(p),Q4=fmt(q))
def main():
    n=norms()
    src=b.read
    def rep(k):
        d=src(k)
        if k=='density_hist_scale/movie':d['candidates']['norm']=n
        return d
    try:
        b.read=rep
        v=b.result()
    finally:b.read=src
    assert v['norm']==n
    old=read('fisher_cost/balanced')
    assert old['matrix']==v['matrix']
    orig=audit.read
    def tmp(k):
        if k=='fisher_cost/balanced':return v
        return rep('density_'+k)
    try:
        audit.read=tmp
        v['check']=audit.main()
    finally:audit.read=orig
    for cam in 'AB':
        assert F(v['check']['cameras'][cam])<F(old['movie']['fees'][cam]['KL_upper'])
    return v
if __name__=='__main__':
    assert __debug__
    data=main()
    print(json.dumps([data['norm'],data['check']],indent=1))
    path=here/'checked.json'
    if '--store'in sys.argv:
        with path.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert data==json.loads(path.read_bytes())

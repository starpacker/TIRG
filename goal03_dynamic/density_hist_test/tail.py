"""Check every outer energy against the independent floating diagnostic."""
from reconstruct import *
def test(root,n):
    cert=read(root,f'high{n}')
    fl=read(root,f'survey{n}')
    counts=read(here,'counts')
    assert cert['seen']==fl['counts']==[counts[k][n]for k in ('orbit','oriented')]
    cap=20 if n==7 else 18
    result={}
    for key,src in cert['sums'].items():
        m={int(k):F(v)for k,v in src.items()}
        t={j:F.from_float(t)*(F(1487*n,500)+9*j)for j,t in enumerate(fl['norms'][key])if t and j>cap}
        assert set(t)==set(m)
        diff=[m[j]/t[j]-1 for j in t]
        assert 0<min(diff)<=max(diff)<F(1,10**9)
        result[key]=dict(bands=len(m),mass_upper=float(sum(m.values())),survey=float(sum(t.values())),
                         min_slack=float(min(diff)),max_slack=float(max(diff)))
    return result
if __name__=='__main__':
    root=Path(sys.argv[1]) if len(sys.argv)>1 else base.parent/'density_hist_poisson'
    info={n:test(root,n)for n in (7,8)}
    print(json.dumps(info,indent=1))
    save('tail',info)

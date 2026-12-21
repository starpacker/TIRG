from motion import *
sys.path.insert(0,str(folder.parent/'density_odd_center'))
import project as P
def scalar():
    terms=dict(P.polys())
    norm=old.load('density_odd_center/center.json')
    for k in terms:
        assert P.fmt(old.cov(terms[k]))==norm[str(old.K[k])]['mass']
    out=Counter()
    for k,R in old.legs(old.Y):
        v=terms[k]
        for p in R:
            y=Counter()
            for H,x in v.items():
                y[tuple(sorted((*H,p)))]+=x
                if old.neg(p) in H:
                    i=H.index(old.neg(p))
                    y[H[:i]+H[i+1:]]+=x*H.count(old.neg(p))/old.q[p]
            v=y
        out.update(v)
    agg=old.value(out)
    return dict(F=old.fmt(old.sq(F(norm['45']['mu2']))),G=agg['mu'],diag=agg)
if __name__=='__main__':
    row=scalar();print(row,flush=True)
    f=folder/'center.json'
    if '--write'in sys.argv:
        with f.open('x')as fp:json.dump(row,fp,indent=1);fp.write('\n')
    else:assert row==json.loads(f.read_bytes())

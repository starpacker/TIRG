"""Projection and sparse D4 fold arithmetic, kept outside the terminal Gram."""
from direct import *
def fees():
    data=table('project')
    stages=defaultdict(dict)
    for s,a in data.items():
        v={j:F('1.00001')*w for j,w in enumerate(a['norms']) if j}
        # Computed projection residual plus errors applying two factors.
        z={j:F('1.00001')*a['res'][j]+F('1e-11')*w for j,w in v.items()}
        z[6]+=F('1e-11')*a['major']
        for lab in a['labels']:
            stages['projection'][lab]=r.apply(z,True)
            stages['sparse'][lab]=r.apply({j:F('6e-8')*w for j,w in v.items()},True)
            stages['linear'][lab]={6:F('.00036')*v[6]}
    p={t:r.charge(x) for t,x in stages.items()}
    return dict(rows=p,total=r.dec(sum(F(v['total'])for v in p.values())))
if __name__=='__main__':print(json.dumps(fees(),indent=1))

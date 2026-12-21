"""Float pilot only. Strong correction selected in a physical subspace."""
from bound import *
import numpy as np
def extend():
    z=S.zero
    for n in range(1,6):tags['z'+str(n)]=(z,)*n
    tags['T0']=tuple(k for k in tags['T1'] if k!=z)
    for n in range(3,5):tags['T'+str(n)]=tuple(sorted(tags['T0']+(z,)*n))
    for x,y in [((-1,0,0),'a'),((-1,-1,0),'d'),((-2,-1,0),'c')]:
        for n in range(4):
            tags[y+str(n)]=tuple(sorted((x,S.neg(x))+(z,)*n))
    for n in range(3):
        tags['R'+str(n)]=tuple(sorted(((-1,-1,0),(1,0,0),(0,1,0))+(z,)*n))
def price_rows(raw):
    center=raw[()]
    rows={}
    for e in [F(1),F(),F(1,2),'mean']:
        for (g,b),v in data(raw,e).items():
            if b==0 and e!=1:continue
            c,p=price(g,b,v,e)
            if (g,b) not in rows or rows[g,b][0]>c:rows[g,b]=(c,p,e)
    summary=Counter()
    for (g,b),(c,p,e) in rows.items():summary[g+b]+=c
    return dict(center=lower(center),upper=upper(sum(summary.values())),by_rank={d:upper(v) for d,v in sorted(summary.items())},by_split={str(k):[upper(x),p,str(e)] for k,(x,p,e) in sorted(rows.items())})
def assemble(names,controls):
    raw=Counter()
    for name,v in controls.items():
        x=F(v)
        for k,w in column(name).items():raw[k]+=w*x
        raw[tags[name]]-=unit*x
    for name in names:raw[tags[name]]+=unit*F(bounds[name][0])
    return raw
def initial(names):
    ids=list(tags)
    N=len(ids)
    C=np.zeros((N,N))
    b=np.zeros(N)
    for j,k in enumerate(ids):
        col=column(k)
        for i,tag in enumerate(ids):C[i,j]=float(col.get(tags[tag],0))/unit
        if k in names:b[j]=float(F(bounds[k][0]))
    x=np.linalg.solve(np.eye(N)-C,b)
    return {k:f'{v:.10g}' for k,v in zip(ids,x) if abs(v)>1e-15}
if __name__=='__main__':
    alltags=list(tags)
    extend()
    labels=[['T2'],['T1'],['T1','T2'],['H0'],alltags]+[
        ['T1','T2']+['H'+x for x in items] for items in ('0','04','034','34','234','0234','1234')]
    print(json.dumps({'+'.join(L):initial(L) for L in labels},indent=1))

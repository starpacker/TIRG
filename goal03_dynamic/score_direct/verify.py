"""Verify static score integration and a stronger two-test dual certificate."""
from common import *
from math import ceil
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.tail_cv.verify import P,y,v,z,U,upper,convert,certify
ref=load('score_apply/static')
score=load('score_pde/checked')
def validate():
    count=0
    for k,a in zip(mm.K,'adc'):
        for j in range(5):
            weighted=sum(comb(j,r)*budget(k,j-r,r) for r in range(j+1))
            assert out(weighted)==ref['moments'][str(k)]['2'][j]
            if not j:continue
            n=str(j)
            q=F('2.974')+k
            rr=ref['details'][a][n]
            s=score[str(k)][n]
            assert rr['before']==s['Dminus2']
            mm2=list(map(F,ref['moments'][str(k)]['2']))
            test=F(4,3)*(q*q*mm2[j]+(2*j*delta)**2*(mm2[j-2] if j>1 else 1/(2*delta)))
            assert out(test)==rr['cross']
            r=4*F(s['velocity2'])+2*old.radial(j)+test
            assert out(old.radial(j))==ref['radial'][j]
            assert out(r)==rr['raw'] and out(min(r,F(s['Dminus2'])))==ref['Dminus2'][a][j]
            count+=1
    return count
@cache
def h(m,d,s,k):return upper(m,d,s,k,False)
def build(K,p,terms):
    q=K+F('2.974')
    n=mm.h.sized[K]
    costs=F()
    chi=U**p
    A,C=P(0),P(0)
    sources={k:P(0) for k in (9,81)}
    total=F()
    for row in terms:
        label,*args,x=row
        x=F(x)
        assert x>=0
        if label in ('mass','slot'):
            i,j=args
            cost=x*y**(2*i)*(delta*v)**j
            if label=='mass':A+=cost
            else:C+=cost
            costs+=x*budget(K if label=='slot' else 0,i,j)
        elif label=='aux':
            j,b,s=args
            assert j>=1 and F(b)>0
            for k in sources:sources[k]+=x*h(j,F(b),F(s),k)
        else:
            assert label=='f' and F(args[0])==delta
            total+=x
    f=total*chi
    A-=2*chi*(z*z+v-F('3.948'))+2*f
    C-=U**(p-2)*(((2*q+total)*U-4*p*delta)**2/3
                       +total*(8*p*delta*U-2*q*U**2))
    stats=[]
    for k,X in sources.items():
        for slot in [P(0),v/n]:
            W=A-X+slot*(C-total*h(p,delta,0,k))
            stats.extend(certify(convert(W,sgn,ax)) for sgn in (-1,1) for ax in (0,1))
    raw=costs+4*F(score[str(K)][str(p)]['velocity2'])
    return dict(Dminus2=out(raw),extra=out(costs),boxes=sum(a for a,b in stats),
                depth=max(b for a,b in stats))
def run():
    r=validate()
    data=json.loads((here/'refined.json').read_bytes())
    values={key:build(*map(int,key.split('_')),rows) for key,rows in data.items()}
    d={a:list(v) for a,v in ref['Dminus2'].items()}
    for key,row in values.items():
        k,p=map(int,key.split('_'))
        a='adc'[mm.K.index(k)]
        assert F(row['Dminus2'])<F(d[a][p])
        d[a][p]=row['Dminus2']
    return dict(verified=r,new=values,Dminus2=d)
if __name__=='__main__':print(json.dumps(run(),indent=2))

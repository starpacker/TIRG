"""Exact pointwise certification of direction-wise velocity prices."""
from prices import *
from math import lcm
from collections import Counter
sys.path.insert(0,str(here.parent/'tail_cv'))
from verify import P,y,v,U,upper,convert,certify
@cache
def fee(j,b,e):
    assert 1<=j<=4 and b>0 and e>0
    return cost(j,b,0)/4+j*j*(F('.15')+b/2)/e*cost(j-1,b,0)+F('.065')*max(1,b/delta)**j*tail(j,475)
def shift(p,l,h):
    m,n=map(max,zip(*p))
    x=P({(0,1):F(1)})
    assert 0<=l<=h
    r=P(1)+x
    t=P(l)+h*x
    rows=Counter()
    for (i,j),c in p.items():
        for (_,k),w in (t**j*r**(n-j)).items():rows[i,k]+=c*w*3**i
    q=lcm(*(v.denominator for v in rows.values()))
    return [[int(rows[i,j]*q) for j in range(n+1)] for i in range(m+1)]

def cover(L,B,J,R):
    # On a polygon in (A,V), affine in A for given V.
    # L + R*A is the shell polynomial coefficient.
    result=[]
    for k in [9,81]:
        W=L+R*k*v
        if J is None:
            W=sum(x*y**i*(v+B/F(k))**j for (i,j),x in W.items())
            result.extend(certify(convert(W,sgn,ax)) for sgn in (-1,1) for ax in (0,1))
        else:
            M=shift(W,B/F(k),J/F(k))
            result.extend([certify(M),certify([[-x for x in row] if i%2 else row for i,row in enumerate(M)])])
    for A in (B,J):
        if A is None or A==0:continue
        W=L+R*A
        M=shift(W,A/F(81),A/F(9))
        result.extend([certify(M),certify([[-x for x in row] if i%2 else row for i,row in enumerate(M)])])
    return sum(a for a,b in result),max(b for a,b in result)

@cache
def source(j,b):
    V=upper(j,b,F(),9,False)
    R=upper(j,b,F(),81,False)-V
    assert all(k>0 for i,k in R)
    return (y*y+b*v)**j,V/2,P({(i,k-1):x/144 for (i,k),x in R.items()})

def prove(K,p,d):
    penalty=F(d['A'])
    extra=F(d['B'])
    assert min(penalty,extra)>=0
    f=P(penalty)
    g=f+extra-U**p
    a=P(0)
    c=P(0)
    r=P(0)
    w=F()
    for j,b,e,c0,x in d['weights']:
        b,e,c0,x=map(F,[b,e,c0,x])
        assert 0<=c0<=F('.32') and x>=0
        H,H9,Q=source(j,b)
        f+=x*((c0-e)*H-H9+9*v*Q)
        g+=x*((1-e)*H-H9+9*v*Q)
        r-=x*Q
        a+=x*K*H
        c+=x*K*H*F('.0004')/(1-c0)
        w+=x*fee(j,b,e)
    groups=[]
    for k in [9,81]:
        G=f+k*v*r
        groups.extend(certify(convert(G,sgn,ax)) for sgn in (-1,1) for ax in (0,1))
    b=0
    for t in range(1,23,2):
        j=min(475,t*(t+2))
        L=g+a*(1-F('.03058')*t/2)
        R=r-c-a*F('.03058')/(2*t)
        assert 1-F('.03058')*(t+F(j,t))/2-F('.0004')*j/F('.68')>0
        groups.append(cover(L,b,j,R))
        b=j
    assert b==475
    L=g+a*(1-F('.03058')*22)-c*b
    groups.append(cover(L,b,None,r))
    W=read('six_defect/weighted.json')
    n=h.sized[K]
    result=(penalty*F(W['W'][0])+w)/n+extra*F(W['mode'][str(K)][0]['upper'])
    return dict(velocity2=out(result),fee=out(w),boxes=sum(t[0] for t in groups),
                max_depth=max(t[1] for t in groups))
def run():
    assert max(F(k*k,625)/d[i] for i,k in grid.items() if k)==F('.15')
    assert 21**2<475<22**2
    assert F(123,2500)/(F('.03058')*21+F('.0004')*475)<F('.065')
    s=json.loads((here/'params.json').read_bytes())
    rows={k:{p:prove(int(k),int(p),d) for p,d in row.items()} for k,row in s.items()}
    force=read('force_review/rms.json')
    old=read('collapse/estimate.json')['Dminus2']
    for k,slot in zip(('9','18','45'),'adc'):
        for j in range(1,5):
            r=rows[k][str(j)]
            upper=(F(force[k]['D'][j])+2*rt(F(r['velocity2'])))**2
            ref=F(old[slot][j])
            r.update(Dminus2=out(min(upper,ref)),old_Dminus2=out(ref))
    return rows
if __name__=='__main__':print(json.dumps(run(),indent=2))

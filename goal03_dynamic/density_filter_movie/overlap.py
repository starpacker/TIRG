"""Frozen c against a d^2, paired with the camera score and the independent finite-drive bound."""
from score import *
def overlap():
    shifted=tensors('A')
    (a,d,c)=camera('A')[:3]
    u=v=F()
    for sign in (1,-1):
        def mk(k):return k if sign==1 else neg(k)
        I=tuple(map(mk,(a,d,d,c)))
        order=sorted(range(4),key=lambda k:I[k])
        W=tuple(I[j]for j in order)
        L,R,m=shifted[W]
        assert m==2
        for j in range(4):
            for t in [1,-1]:
                F0=(j,j,j,j+1)if t==1 else (j+1,j+1,j+1,j)
                z=tuple(F0[k]for k in order)
                u+=F(t*L[z],8*scale**6)
                v+=F(t*R[z],8*scale**6)
    nu=noise()
    @lru_cache(None)
    def S(k,i,j):return E(-rates[k]*abs(i-j))/q[k]+(nu[rates[k]]if i==j else 0)
    edges=[(s,s+1,1)for s in range(4)]+[(s+1,s,-1)for s in range(4)]
    den=sum(x*y*S(a,i,l)*S(d,i,l)**2*S(c,j,p)for i,j,x in edges for l,p,y in edges)/16
    assert den>0
    err=F(1,10**29)
    assert u+v>err
    w=F(1,10**13)
    def interval(p,q):return [printq(p,False),printq(q)]
    fee=[(u+v-err)**2/(2*den*(1+w)),(u+v+err)**2/(2*den*(1-w))]
    coeff=load('density_filter_movie/checked.json')['A']['charges']
    def ratio(k):
        a,b=map(F,coeff[k]['total'])
        return interval(fee[0]/b,fee[1]/a)
    return dict(lead_mean_static=interval((u-err)/2,(u+err)/2),
                lead_mean_history=interval((v-err)/2,(v+err)/2),
                lead_mean=interval((u+v-err)/2,(u+v+err)/2),
                OU_second=interval(den*(1-w),den*(1+w)),lead_contribution=interval(*fee),
                relative_total=ratio('all'),relative_resonance=ratio('quartet'))
if __name__=='__main__':
    data=overlap();print(json.dumps(data,indent=2))
    out=home/'overlap.json'
    if '--write'in sys.argv:
        with out.open('x',encoding='ascii')as f:json.dump(data,f,indent=2);f.write('\n')
    else:assert json.loads(out.read_bytes())==data

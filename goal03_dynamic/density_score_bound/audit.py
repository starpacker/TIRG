"""Independent ordered triple sums for all momentum bins used in the proof."""
from bound import *
def direct(j,m):
    rows=[Counter() for i in range(m+1)]
    n=j+m
    assert n>=1
    signed=0
    for seq in product(index, repeat=n):
        out=sum(seq)
        if out not in index: continue
        signed+=1
        I=seq[:j]
        J=seq[j:]
        h=sum(index[k] for k in I)
        coef=1
        if n==2:coef=(5*(h+sum(index[k] for k in J)-index[out])-206)**2
        for k in J:coef*=v[k]
        total=sum(I)
        rows[0][total,h]+=coef
        for s,k in enumerate(J,1):
            total+=k
            rows[s][total,h]+=coef
    return rows,signed
def check_bins():
    many={0:[(0,0,gaussian())]}
    for j,options in ((1,[(2,'2.2'),(0,'.67')]),(2,[(6,'12'),(0,'5')])):
        many[j]=[]
        for r,t in options:
            alpha=F(r-1,r) if r else F(1)
            t=F(t)
            many[j].append((alpha,t,bins(j,F(1),t,lambda x:power(x,alpha))))
    count={}
    for n in (1,2,3):
        N=set()
        for j in range(min(2,n)+1):
            m=n-j
            rows,hits=direct(j,m)
            N.add(hits)
            factor=[None,lin**2,F(1,500**2),F(1,36)][n]*comb(n,j)**2/den**m
            for alpha,t,tab in many[j]:
                inv={k:(F(ceil(power(1/(1+t*F(k,j)),alpha)*base),base) if j else F(1))
                  for k in range(0,81*j+1,9)}
                for s,counters in enumerate(rows):
                    total=Counter()
                    for (k,h),x in counters.items():total[k]+=x*inv[h]
                    result={k:mass*factor for k,mass in total.items() if mass}
                    assert result=={k:mass for k,mass in tab[m,s].items() if mass}
        assert len(N)==1
        count[n]=N.pop()
    return count
if __name__=='__main__':
    assert __debug__
    count=check_bins()
    assert run()==read('density_score_bound/checked')
    print(json.dumps(dict(ordered_sequences=count,matched=True),indent=1))

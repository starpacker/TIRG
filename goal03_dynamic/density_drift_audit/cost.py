"""Independent low-word Burnside count and rational operation envelopes."""
from test import V,G,s,idx,prod,beta,cov,b2,dot,lcm
from dual import read,Q,upper,root,here,json,sys
from collections import Counter

def burnside():
    z=(0,0,0)
    totals=Counter()
    for g in G:
        seen=set()
        # An invariant multiset contains each point of a cycle equally often.
        dp=[Counter()for n in range(6)]
        dp[0][z]=1
        for j in range(123):
            if j in seen:continue
            k=j;t=[]
            while k not in seen:
                t.append(k);seen.add(k)
                k=g[k]
            assert k==j
            m=len(t)
            if m>5:continue
            a,b,c=(sum(V[u][i]for u in t)for i in range(3))
            for n in range(m,6):
                for (x,y,w),weight in dp[n-m].items():
                    p,q,r=x+a,y+b,w+c
                    if p*p+q*q+r*r<=9*(5-n)**2:
                        dp[n][p,q,r]+=weight
        assert len(seen)==123
        for i,D in enumerate(dp):totals[i]+=D[z]
    assert all(x%48==0 for x in totals.values())
    return [totals[j]//48 for j in range(6)]

def constants():
    w=sum(cov)
    c0=beta+beta**3/6+sum(x*(Q('.18')*dot(k,k)+beta/2)for k,x in zip(V,cov))
    c1=root(w)*(Q('1.974')+beta**2/2+w/2)
    c2=d2=Q()
    small=Q(10);worst=Q()
    add=lambda x,y:tuple(a+b for a,b in zip(x,y))
    P=Counter();L=lcm(*s);v=[500*L//x for x in s]
    for i,x in enumerate(V):
        for j,y in enumerate(V):
            p=add(x,y)
            P[p]+=v[i]*v[j]
            if p not in idx:continue
            # Use the squared-shell identity in the spatial code, with either input signed.
            assert b2(i,j)==Q('-.412')-Q('.09')*(dot(p,p)-dot(x,x)-dot(y,y))
            q=abs(b2(i,j));other=Q('.412')+Q('.18')*abs(dot(x,y))
            small=min(small,q);worst=max(worst,other/q)
            c2+=2*q*q*cov[i]*cov[j]
            d2+=2*other*other*cov[i]*cov[j]
    c3=Q(sum(x*v[i]for z,x in P.items()for i,y in enumerate(V)if add(z,y)in idx),6*L**3)
    assert c0<8 and c1<10 and c2<4 and c3<4 and d2>4
    assert small==Q('.052') and worst<15
    return dict(force=list(map(upper,[c0,c1,root(c2),root(c3)])),
                min_abs_b2=str(small),max_b2_condition=str(worst),wrong_quadratic=upper(root(d2)))

def run():
    x=burnside()
    assert x==[1,1,10,54,782,10745]
    pair=(123+1)//2
    trip=(123**2+3*123+2)//6
    nctl=x[4]*4*trip+x[5]*5*(trip+pair)
    vis=read('density_full_drift/push')['visits']
    h=read('density_full_mark/gradient')
    ranks=h['orders']
    a=[1,2,4,15,16,17,8,12]
    slot=Q(read('density_slot_error/checked')['bounds']['combine_roundoff']['vector'])
    pp=Q('1e-6')
    assert all(root(t[5]/(1-pp))+2*slot<r for r,t in zip(a,h['terms'][1:]))
    depths=[max(map(sum,zip(*vis))),nctl,ranks[8]*28+ranks[7]*7]
    other=[sum(i*y for i,y in enumerate(ranks)),read('density_full_drift/lateral')['spectators']*pair]
    assert max(depths)+100000<=2*10**8 and max(other)+100000<=2*10**9
    assert Q(2*10**8,2**52-2*10**8)<Q('1e-7')
    assert Q(2*10**9,2**52-2*10**9)<pp
    return dict(words=x,coefficient_depths=depths,positive_depths=other,**constants())

if __name__=='__main__':
    result=run()
    print(json.dumps(result,indent=1))
    dest=here/'cost.json'
    if '--write'in sys.argv:
        with dest.open('x',encoding='ascii')as f:
            json.dump(result,f,indent=1);f.write('\n')
    elif dest.exists():assert result==json.loads(dest.read_bytes())

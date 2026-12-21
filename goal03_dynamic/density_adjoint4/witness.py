"""Check selected words by applying the original vertex, not the divided-power recurrence."""
from certificate import *
def run():
    h,g,l,a,w=low()
    vals,x=small(h,l,a,w)
    aa=dict(zip(h,a))
    tests=Counter()
    maxerr=F()
    tests_h=[]
    with native('witness.c') as api:
        setup(api,h,g,vals)
        api.probe.argtypes=[ct.c_void_p,ct.c_int]
        api.probe.restype=ct.c_int64
        for d,left in [(6,2),(6,3),(7,3),(8,4)]:
            u=[h for h in g if len(h)==left];v=[h for h in g if len(h)==d-left]
            for i in range(20):
                H=bytes(sorted(u[(5*i+2)%len(u)]+v[(83*i+5)%len(v)]))
                if i==0:H=bytes([61])*d
                tests_h.append(H)
        for H in [z for z in g if len(z)==4][::30]:
            K=H[:3]+bytes(122-i for i in H[:3])
            tests_h.append(bytes(sorted(K)))
        for H in tests_h:
            d=len(H)
            y=F()
            for t,x in enumerate(H):
                rem=H[:t]+H[t+1:]
                for j in range(4):
                    for pick in combinations(range(d-1),j):
                        A=bytes(rem[l]for l in pick)
                        V=bytes(b for i,b in enumerate(rem)if i not in pick)
                        for n in range(min(3-j,4-len(V))+1):
                            for U,b in c.vertex(x,A,n):
                                y+=F(b,c.B)*aa[c.canon(V+U)]
            exact=y*F(prod(c.q[i]for i in H),500**d)*T
            cp=api.probe(H,d)
            assert abs(cp-exact)<=200
            maxerr=max(maxerr,abs(cp-exact))
            tests[str(d)]+=1
    return dict(checked=tests,max_error_units=up(maxerr),allowed=200)
if __name__=='__main__':
    result=run()
    print(json.dumps(result,indent=1))
    if '--store'in sys.argv:
        with (base/'witness.json').open('x',encoding='ascii')as f:json.dump(result,f,indent=1);f.write('\n')
    else:assert result==read('density_adjoint4/witness')

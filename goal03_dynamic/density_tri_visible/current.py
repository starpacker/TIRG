"""The true visible radial phase current against a polynomial test."""
from proof import *
from math import factorial
def current():
    out=Counter();cancel=Counter()
    for i in O:
        [(p,q,w)]=[(j,k,x)for j,k,x in pairs(i)if j in O and k in O]
        assert 122-i not in (p,q) and i not in (p,q)
        cancel[bytes(sorted((p,q,122-i)))]+=Q[i]*w
        for d in (1,2,3):
            for L,n in z.replacement(-z.w[i],d):
                if d==1:v=z.S.lin
                if d==2:v=(Q[L[0]]+Q[L[1]]-Q[i]-F('44.174'))/100
                if d==3:v=F(-1,6)
                # :x_p x_q: :x_L: with only cross pairings.
                def emit(R,H,c):
                    if not R:out[z.canon(H)]+=c*n*v*w;return
                    a=R[0]
                    emit(R[1:],H+bytes([a]),c)
                    for l,u in enumerate(H):
                        if u+a==122:emit(R[1:],H[:l]+H[l+1:],c/Q[a])
                # p and q never pair.
                emit((p,q),L,F(1))
    assert not any(cancel.values())
    return Counter({H:x for H,x in out.items()if x})
if __name__=='__main__':
    S=current()
    v,b=initial(S)
    print(S[b''],float(S[b'']),Counter(map(len,S)),{n:float(sqrt(y))for n,y in variance(v,b).items()})

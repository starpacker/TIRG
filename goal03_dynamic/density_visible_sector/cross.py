"""Exact fourth degree charge, averaged over all 12 distinct axis images."""
from sector import *
from visible import Q
from itertools import permutations,product
from math import factorial as fac
def coef(k,p,q):
    return ((K[p]-K[k])*Q[p]+(K[q]-K[k])*Q[q])/(50*(Q[k]+Q[p]+Q[q]))
def projection(camera):
    L=geometry(camera)[0][:3]
    images=set()
    for perm in permutations(range(3)):
        for signs in product([-1,1],repeat=3):
            images.add(tuple(sorted(tuple(i[j]*s for j,s in zip(perm,signs))for i in L+list(map(neg,L)))))
    assert len(images)==12
    h=Counter()
    for O in sorted(images):
        for k,p in product(O,repeat=2):
            q=minus(k,p)
            if q not in O:continue
            b=coef(k,p,q)
            for i in K:
                j=minus(neg(k),i)
                if j not in K:continue
                c=coef(neg(k),i,j)*b/len(images)
                if i not in O or j not in O:c*=2
                # J_k times (2 U_{-k} - J_{-k})
                h[tuple(sorted((p,q,i,j)))]+=c
                for a,x in enumerate((p,q)):
                    for b1,y in enumerate((i,j)):
                        if x==neg(y):
                            h[tuple(sorted(((p,q)[1-a],(i,j)[1-b1])))]+=c/Q[x]
                            if not a:
                                assert q==neg((i,j)[1-b1])
                                h[()]+=c/(Q[x]*Q[q])
    var=Counter()
    for word,w in h.items():
        if not word:continue
        assert w==h[tuple(sorted(map(neg,word)))]
        var[len(word)]+=w*w*prod(fac(j)for j in Counter(word).values())/prod(Q[i]for i in word)
    mean=h[()]
    assert mean==sum(geometry(camera)[-1].values(),F())/2
    return mean+sig*root(sum(var.values(),F())),dict(mean=dec(mean),two=dec(var[2]),four=dec(var[4]))
if __name__=='__main__':
    for cam in 'AB':
        x,y=projection(cam)
        print(cam,dec(x),y)

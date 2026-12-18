"""Bound all error legs before dropping the 12-triangle orbit average."""
from orbit import *
from math import factorial,prod
from mass import q,alpha,c,cubic,h,sig,dual,mu
def pairs():
    return [(-2,1/R(12)),(-1,7/R(12))]+[(i,share(i)) for i in J]
def multiplicity(i,z):
    return i==z or z==-2
def overlap(i,z,d):
    return factorial(2*d) if multiplicity(i,z) else factorial(d)**2
def power(i):return pair.M[pair.I[i]].b
def initial():
    det=max(abs(sum(c[i]*(alpha[i]**k-(alpha[i-1]*alpha[(i+1)%3])**k) for i in J)).b for k in range(1,5))
    price=sum(t*prod(overlap(i,z,1) for i in J)*min(power(i) for i in J) for z,t in pairs())
    return (det*price**R('.25')/s(R(prod(q)))).b
@lru_cache(None)
def fixed(i):
    j,k=(i+1)%3,(i+2)%3
    # |V V'|^4 on the initial field, after taking the rms over triangles
    # and expanding the square of the sum. The two gradients have known L8.
    v=sum(t*s(overlap(j,z,2)*overlap(k,z,2)*min(power(j),power(k))) for z,t in pairs())
    D=max(abs(mass.D(i,m)).b for m in range(1,5))
    return (4*h*D*cubic(i,8)*v**R('.25')/s(R(q[j]*q[k]))).b
def mixed(i,j,k,r,hit):
    def term(z):
        def moment(m,d):
            return power(i)*overlap(i,z,d)*overlap(k,z,d)*sig(m,k)**(4*d)/R(q[i])**(2*d)
        return s(dual([(moment(m,2),moment(m,4)) for m in range(1,5)],r,hit))
    v=sum(t*term(z) for z,t in pairs())
    return (4*h*c[i]*cubic(j,8)*v**R('.25')).b
def addenda(r,hit,verbose=False):
    init=initial()
    drift=sum(fixed(i) for i in J)
    cross=sum(mixed(i,j,3-i-j,r,hit) for i in J for j in J if i!=j)
    twin=sum(c[i]*(4*h)**2*cubic((i+1)%3,12)*cubic((i+2)%3,12)*mu(12)/s(R(q[i])) for i in J)
    total=init+drift+cross+twin
    if verbose:display('initial,drift,cross,pair,total',init,drift,cross,twin,total)
    return min(total.b,mass.addenda(r,hit,verbose).b)
if __name__=='__main__':
    assert __debug__
    for y,g in [('5.6',265),('5.9',295)]:
        r,p=gate(y,g,0)
        addenda(r,4*p,True)
    W.M.rebase.guard()

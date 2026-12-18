"""Price the skew coefficient with the fourth norm once, explicitly."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'b_noise'))
import edge,mixed,projected
from orbit import *
def fixed(i,half=False):
    j=(i+1)%3
    k=3-i-j
    dt=1/R(1000)
    q=mass.q
    U=dirichlet.bound(i)
    hess=P.gnorm(j,4)**2+P.gnorm(k,4)**2
    fourth=4*U/(q[j]*q[k])
    cross=s(s(fourth)*hess)
    D=dt**2*s(U)*P.gnorm(j,4)*P.gnorm(k,4)
    if half:return D+dt*s(dirichlet.kappa*(U+dt*cross**2))
    return D+dt*s(dirichlet.kappa)*(s(U)+s(dt)*cross)
def main():
    assert __debug__
    iv.dps=50
    mixed.skew=fixed
    for i in J:display('corrected J',i,fixed(i))
    avg=projected.price(True,mixed.grad)
    fourth=edge.prices(False)
    raw=json.loads((root/'goal03r3/joint.txt').read_text('utf8').splitlines()[-1])
    N=W.M.C.n48(F(raw['prep']['even']),F(raw['prep']['odd']),False)
    r=max(row[1] for row in radii.frontier(N,False))
    v=radii.support(N,False)
    candidates=[avg+r*fourth,H.k*avg+v*fourth,s(1+r*r)*fourth]
    assert (1+r*r)*avg*avg<fourth*fourth
    candidates.append(avg+r*s(fourth*fourth-avg*avg))
    noise2=noise.cost(r,v,False)
    correction=R('.48')**2*R('3.26155e-8')
    second=min(row.b for row in candidates)+noise2+correction
    mu=R('8.43205617026e-6')
    print('second, KL',second.b,(2*mu**2/second).a)
    mixed.skew=lambda i:fixed(i,True)
    price2=projected.price(False,mixed.grad)
    tight=noise.lift(price2,fourth,r,v)+noise2+correction
    print('half-axis m, second, KL',price2.b,tight.b,(2*mu**2/tight).a)
    W.M.rebase.guard()
if __name__=='__main__':main()

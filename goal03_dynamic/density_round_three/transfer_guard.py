"""A3 backward errors in nodal fields and signed frame coefficients."""
from norms3 import *
import mpmath as mp
import importlib.util
spec1=importlib.util.spec_from_file_location('lag_bound',base3.parent/'density_interp_three'/'bound.py')
bd=importlib.util.module_from_spec(spec1);spec1.loader.exec_module(bd)
F=bd.F
def extended(E):
    data=read(base3/'nodes.json')[code(E)]
    assert max(data['dims'].values())<=120000
    x=data['norms']
    def rms(A):return np.sqrt((np.array(A)**2)@Time(18).N.w)
    vals={k:[F(int(np.ceil(t*1.000001*1e15)),10**15)for t in rms(v)]for k,v in x.items()}
    vals['0']=bd.vector();vals['0'][1]=bd.sqrtup(1/bd.q(active(E)))
    return vals
M=lambda j,v: bd.force(j,v)
def scale(a,v):return bd.times(F(a),v)
def ev(c):
    # Treat all projected node arithmetic as a perturbation of the exact 18-node implementation.
    high=F('1e-9');conv=F('4e-12');h0=4*bd.h
    X=extended(c)
    d0=scale('1e-13',X['0'])
    errors=[d0]
    for j in (1,2,3):
        U=M(j,errors[-1])
        b=M(j,X[str(j-1)])
        U=bd.add(U,scale('4e-10',b))
        errors.append(scale(h0,U))
    highsource=scale(h0,M(3,X['2']))
    highsource[:6]=[F(0)]*6
    dW=bd.add(M(4,errors[3]),scale(high,M(4,highsource)),scale('4e-10',M(4,X['3'])))
    U4=scale(h0,bd.add(dW,scale(conv,X['W'])))
    errors.append(U4)
    # U5 nodal field defects: approximate low-output D5 plus true action on V error.
    # Supply a slightly larger fourth-field error to pay the independent node operation.
    inc=bd.add(U4,scale('4e-10',X['4']))
    rec=[None]*5
    rec[3]=dict(rms=errors[3])
    rec[4]=dict(rms=inc,node=inc,interp=bd.vector(),end_quad=bd.vector())
    infl=bd.record(c,rec)
    terms={k:bd.charges(a)for k,a in infl.items()}
    return errors,terms,infl
def exact_nodes():
    mp.mp.dps=65
    x,w=mp.gauss_quadrature(18,'legendre')
    x=[(a+1)/2 for a in x];w=[b/2 for b in w]
    N=Time(18)
    dx=max(abs(float(a)-b) for a,b in zip(x,N.N.u))+2e-16
    dw=max(abs(float(a)/b-1.)for a,b in zip(w,N.N.w))+4e-16
    w0=np.array(w,float)
    def relative(t):
        B=N.interp(4*float(t[0])*N.N.u)
        exact=np.array([[float(prod((t[1]*y-c)/(b-c)for c in x if b!=c))for b in x] for y in x])
        err=abs(B-exact)+2e-16*abs(exact)
        return np.amax(err),np.maximum(err@np.ones(18),0).max(),float(t[0])*(w0@(err+2e-13*abs(exact)))
    data=[relative(t)for t in zip(N.N.u,x)]
    M=np.array([v[2]for v in data])
    kappa=np.linalg.norm(M*np.sqrt(w0[:,None]/w0[None,:]))
    print('nodes',dx,dw,'Legendre',max(v[0]for v in data),'sum',max(v[1]for v in data),'conv',kappa)
    assert dx<1.e-15 and dw<1.e-13 and kappa<3.e-12
    return dict(dx=dx,dw=dw,L=max(v[0]for v in data),conv=kappa)
def run():
    raw=defaultdict(list)
    data={}
    for E in selected():
        e,v,t=ev(E)
        data[code(E)]=dict(err=[bd.display(y)for y in e],parts=v)
        for label,X in t.items():raw[label].append(X)
    terms={k:bd.charges([bd.add(*r)for r in zip(*xs)])for k,xs in raw.items()}
    cost=bd.charges([bd.add(*r)for r in zip(*(a for v in raw.values()for a in v))])
    print(cost)
    return dict(parts=data,terms=terms,total=cost)
def condition():
    import spectra
    assert abs(F(f.lin)/spectra.h.e1-1)<F('1e-11')
    assert abs(F(f.bias)/spectra.h.e0-1)<F('1e-11')
    i,j=np.indices((123,123));p=mom[i]+mom[j]
    index=np.unique(mom)
    assert np.array_equal(index,mom)
    keep=np.isin(p,index)
    k=np.searchsorted(index,p[keep])
    a,b,c=np.array([q[i[keep]],q[j[keep]],q[k]],np.int64)
    y=a+b+c-44174
    vals=np.stack([t*(y-2*t) for t in (a,b,c)])
    for m,limit in [(2,20),(3,16000)]:
        den=np.abs(vals[:m].sum(axis=0))
        assert den.min()>0 and np.all(np.abs(vals[:m]).sum(axis=0)<limit*den)
if __name__=='__main__':
    ans=run()
    exact_nodes()
    condition()
    dest=base3/'transfer.json'
    if '--store'in sys.argv:
        with dest.open('x')as fp:json.dump(ans,fp,indent=1);fp.write('\n')
    else:assert read(dest)==ans

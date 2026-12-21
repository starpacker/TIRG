"""Exact fourth derivative energy for S=||A||^2, grouped by the visible parity."""
from orbit import *
from math import lcm,factorial
from collections import defaultdict
def rows():
    fac=lambda p,q: -9*dot(p,q) if add(p,q) in modes else 0
    rows=defaultdict(lambda:defaultdict(list))
    for p,q in product(K,repeat=2):
        c=fac(p,q)
        if c:
            i=add(p,q)
            rows[tag(i,p,q)][i].append((p,q,c))
    return rows
def budget(m,indices):
    # All loops over ordered Fourier labels, before symmetrisation.
    up=Counter();B=C=V=F()
    price=Counter();lookup={}
    for k,A in indices.items():
        for p,q,c in A:
            t=F(2*c*c,50**2*modes[p]*modes[q])
            V+=t
            up[p]+=4*t
            B+=2*modes[p]*t
            C+=2*modes[p]*modes[q]*t
            lookup[p,q]=c
    d=tau**2/200 if m==0 else F()
    for p in K:
        if (p,neg(p)) in lookup:up[p]+=4*d*abs(lookup[p,neg(p)])/(50*modes[p])
    for k,A in indices.items():
        for p,q,c in A:
            for r,s,e in indices[neg(k)]:
                u=lookup.get((p,r),0)*lookup.get((q,s),0)
                v=lookup.get((p,s),0)*lookup.get((q,r),0)
                price[modes[p]*modes[q]*modes[r]*modes[s]]+=3*c*e*(c*e+u+v)
    poly=64*sum(F(n,D*50**4)for D,n in price.items())
    low=F(1,2)*sum(v*v for v in up.values())
    s=V+d*d
    s2=root(s*s+low+poly/4)
    # H(x) = a^T V''a ; uniform spatial point fields in the second summand.
    tp=root(12)*V
    sf2=tp+root(tp**2+s**2)
    xf=root(tau)*sf2+2*root(root(105))*root(2*tau*V*sf2)
    xxf=root(3)*tau*sf2+root(2*tau)*xf+root(2)*root(root(10395))*tau*root(2*V*sf2)
    H=max(map(modes.get,indices))*s2+xxf/2
    U=2*((82*root(3)+F(123,2)*root(105)*tau)*B*s2+9*B**2+2*C*s)
    sc=3*(H+root(U))
    h=F(1,1000)
    one=12*h**2*s2**2+12*h**3*s2*sc+h**4*sc**2
    fourth=8*(3+2*root(2))**3*one
    return dict(force2=s,hess2half=low,fourth_der2=poly,force4sq=s2,point4sq=sf2,
                hs1=B,hs2=C,hessian_norm=H,scalar4sq=sc,passive4=fourth)
def combine():
    x=result()
    table=x['entries']
    names=("0","a","d","ad","c","ac","dc","adc")
    allrows=rows()
    m=l=F()
    cap=F(4096);r=F('.109208279');delta=F('4.72e-12')
    for k,row in table.items():
        if k=='adc':continue
        data=budget(names.index(k),allrows[names.index(k)])
        t=F(row['passive_MH_norm'])**2
        m+=t
        l+=root(data['passive4'])
        row.update({name:fmt(val)for name,val in data.items()})
        assert fmt(data['force2'])==row['passive_force2']
    # Common cap comparing visible and hidden parts.
    visible=json.loads((here.parent/'density_mh_observed/checked.json').read_bytes())
    w=visible['power']; v=F(w['visible_norm'])
    assert m*m*(1+r*r)<=l*l
    p=m+r*root(l*l-m*m)+cap**2*delta
    # physical p + data-processing comparison, union edge remains sign invariant
    bad=l*l/cap**4+r*l/cap**2+delta
    c=F(w['fee'])+123*bad
    targets={}
    for i in (1,2,5,10,20):
        b=root(2*(F(visible['prior'])/i-c),False)-v
        targets[str(i)]={"remaining":fmt(b,False),"walsh_rms_if_no_endpoints":fmt(b/root(p),False)}
    x.update(combined={key:fmt(value) for key,value in dict(cap=cap,passive2=m,passive4sq=l,
                       bad=bad,fee=c,visible_norm=v,active2=p,active_norm=root(p)).items()},targets=targets)
    return x
if __name__=='__main__':
    data=combine()
    print(json.dumps(data,indent=1))
    out=here/'combined.json'
    if '--write' in sys.argv:
        with out.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(out.read_bytes())==data

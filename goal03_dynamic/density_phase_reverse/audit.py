from paired import *
def scalar(x,p):
    # Integrate (r^2-x^2)^p against r exp(-r) from x to infinity.
    a=sum(comb(p,i)*(-x*x)**(p-i)*fac(2*i+1)*
          sum(x**l/fac(l)for l in range(2*i+2))for i in range(p+1))
    e=sum(x**j/fac(j)for j in range(90))
    assert radial(x,p)==F(ceil(a/e*10**32),10**32)
def simplex_area(t):
    z=q[c];y=q[a]+2*q[d]
    return sum((-1)**j*t**(j+3)*(y**(j+1)-z**(j+1))/((y-z)*fac(j+3)) for j in range(29))
def check():
    total=load('density_phase_reverse/checked.json')
    rows=load('density_phase_force/checked.json')['rows']
    R=load('density_multiplier_t/inputs.json')
    assert len(rows)==len(total['cells'])==8 and F(rows[0]['F'])<F('3.12')
    e=F(load('hodge_force/checked.json')['i_(D-U) H']['total_energy_upper'])
    assert tau2>=e and (tau2-e)**2>=sigma*sigma*F(R['variance'])
    for x in [F(0),F(1,7),F(12),F(33),F('121.751')]:
        for p in [2,4]:scalar(x,p)
    value=0
    for i,(r,v)in enumerate(zip(rows,total['cells'])):
        lo=h*(1-F(i+1,8));hi=h*(1-F(i,8))
        w=simplex_area(hi)-simplex_area(lo)
        assert 0<=F(v['weight'])-w<F('1.01e-21')
        a2,b2,a4=(F(r[t])for t in ['F','G','F4'])
        z=F(v['radial'])
        b,x=cost(z)
        assert fmt(b*a2*a2+x*a4*a4)==v['loss']
        assert F(v['ball'])**2>=tau2*(b*a2*a2+x*a4*a4+b2*b2/24)
        price=sum(F(v[k])for k in ['Fbase','Gbase','ball','center'])
        value+=price*w
    assert abs(value-F(total['total']))<F('1.01e-21')
    print('eight cells, tail identity, Hodge sphere and area passed')
def forward():
    sys.path.insert(0,str(base.parent/'density_phase_force'))
    import packet
    for k,W in [('F',X),('G',Y)]:
        truth={bytes(idx[p]for p in H):v for H,v in marked(W,1).items()if v}
        assert truth==packet.inp(k)
        print(k,len(truth),'forward inputs agree')
if __name__=='__main__':
    check();forward()

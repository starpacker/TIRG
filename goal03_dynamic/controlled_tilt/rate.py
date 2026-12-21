"""Conjugate hidden convolution, spatial fourth moment before probability norm."""
from basis import *
from math import comb,ceil,prod
u=d.linear
S,o,q=d.S,d.o,d.q

def conv(X):
    s=set(X)
    rows={k:[u.add(i,u.neg(j)) for i,j in row if i in s and j in s] for k,row in mom.pairs.items()}
    rows={k:l for k,l in rows.items() if l}
    assert sum(map(len,rows.values()))==len(X)**2
    v={k:1 for k in rows}
    for _ in range(30):
        w={k:len(l)*v[k]+sum(v[i] for i in l) for k,l in rows.items()}
        ratio=max(F(w[k],2*v[k]) for k in rows)
        v=w
    return up(ratio)

def field():
    b=d.b
    v=sum(1/q(i) for i in S)
    y={k:sum(1/q(i)/q(j) for i,j in row) for k,row in mom.pairs.items()}
    c=[b**4+6*b*b*v+3*v*v,(4*b**3+12*b*v)*up(1/q(o)),(6*b*b+6*v)*up(y[o]),
       4*b*up(sum(y[k]/q(k) for k in S)),up(sum(x*x for x in y.values()))]
    U=u.hermite(c,4)
    h=up(conv(u.N))
    info={}
    for p in range(6,15,2):
        g=up(U[p//4]*U[(p+3)//4],2*p)
        w=up(sum(comb(p,j)*d.angles.displacement(p-j,j,p,0)*h**j for j in range(p+1)),p)
        info[p]=txt(g+w)
    return info

def run():
    install_tilt()
    fld=field()
    sensor=d.read('controlled_tilt/sensor.json')
    proj=d.read('controlled_tilt/project.json')
    ans={}
    for key in 'AB':
        base=d.read('sensor_row/price.json')[key]
        geom=F(base['geom'])
        M=F(sensor[key]['upper'])
        O=set(map(tuple,base['visible']))
        C=conv([k for k in S if k not in O])
        v=proj[key]
        def price(kind):
            U4,U6=(F(v[kind][p]['upper']) for p in ('4','6'))
            coef,p=min((F(x)*up(U4**(2*(p-6))*U6**12,p),p) for p,x in fld.items())
            A=M*U4
            B=geom*(up(C)*coef+F('3.24')*U4**2)
            J=geom*F(2,3)*C*U6**3
            return dict(U4=txt(U4),U6=txt(U6),exponent=p,rates=list(map(txt,(A,B,J))))
        ans[key]=dict(conv=txt(C),field=fld,sensor=sensor[key],visible=v['visible'],
                      hidden=price('hidden'),weighted=price('weighted'))
    return ans
if __name__=='__main__':print(json.dumps(run(),indent=1))

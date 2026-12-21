"""Reversed stationary trajectory with a hidden forcing and the original continuous cameras."""
from flow_moments import *
from fractions import Fraction as F

flow=read('feedback/flow_moments.json')['cost']
V=F(read('channel/rescale.json')['full']['upper'])
tau=F(read('force_cv/checked.json')['norm_upper'])
shell=read('six_defect/shell.json')
bl=[(F(2,z['n']),F(z['upper'])) for z in shell.values()]
O=sum(f*z for f,z in bl)
J=F('.016')
M=500

@cache
def exp(x):
    assert 0<=x<1
    return round_up(sum(x**i/fac(i) for i in range(12))+2*x**12/fac(12))
def neg(x):
    return round_up(1/sum(x**i/fac(i) for i in range(120)))
@cache
def cost_terms(sensor):
    guide={p:F(v['upper']) for p,v in ((int(k),v) for k,v in flow.items())}
    guide[2]=up(V)
    row=read('sensor_row/price.json')[sensor]
    updated=read('sensor_row/improve.json')[sensor]
    def Y(p):return min(F(q['price'][str(p)]['upper']) for q in (row,updated))
    major=min(Y(4)*guide[4],*(Y(p)*up(guide[2]**(p-4)*guide[4]**4,p) for p in (6,8,10,12)))
    # X L6(P;L4(space)) via L6(P x space) and band-limited displacement
    var=sum(1/q(i) for i in S)
    def field(r):
        gauss=sum(comb(r,2*j)*b**(r-2*j)*var**j*prod(range(1,2*j,2)) for j in range(r//2+1))
        return up(gauss,r)+S0[r]+up(122,4)*W[r]
    upperX=field(6)
    geom=F(row['geom'])
    assert geom**2>=F('4.152' if sensor=='A' else '3.898')
    # O X D^2, O |grad D|^2 and O D^3
    multiplier=min(field(p)*up(guide[4]**(2*(p-6))*guide[6]**12,p) for p in range(6,25,2))
    quad=geom*(up(123,4)*multiplier+F('3.24')*guide[4]**2)
    cub=F(2,3)*geom*up(123)*guide[6]**3
    # On A>M the omitted hidden active difference also reaches the control.
    prob=neg(F('.3')*M-F('95.324'))
    tail1=F('.36')*up(11)*up(M)*up(prob,4)*guide[4]
    tail2=F('3.24')*up(11)*up(prob,6)*guide[6]**2
    assert F('.3')*M>2
    return dict(linear=major,quadratic=quad,cubic=cub,tail1=tail1,tail2=tail2,X=upperX)
def err(c,g):
    return ((c['linear']+(c['quadratic']+c['cubic']*g)*g)*g,
            (c['tail1']+c['tail2']*g)*g)
@cache
def cross(g):
    return up(g*g*V+sum(max(0,f*(f-2*g))*z for f,z in bl))
def parab(a,b):
    assert b>=0
    t=tau if a>=0 else min(tau,-b/(2*a))
    return (a*t+b)*t
@cache
def prices():
    # E T . OU = E T . (f-lambda) U - lambda ||T||^2
    return [(F(i,100),cross(F(i,100))) for i in range(34)]
def visible():
    return O+min(parab(F(1,3)-2*m,2*r) for m,r in prices())
def loss(y):
    assert 0<=y<=1
    return (1-y)**2*V+y*(2-y)*O+min(parab(2*y*(1-m)-1,2*y*r) for m,r in prices())
def certified(sensor,start,end,power=1,n=256):
    assert 0<=start<=end<=1 and power>=1
    c=cost_terms(sensor)
    vis=visible()
    scale=J*exp(J*(F('.008')*M/F('.9514')-1))
    speed=lambda t:start+(end-start)*t**power
    G=lambda t:start*t+(end-start)*t**(power+1)/(power+1)
    base=add=tail=F()
    r=up(vis)
    # For fixed (v,U), the square of the main control is convex in the forcing.
    prev=loss(start)
    for j in range(1,n+1):
        t=F(j,n)
        y=speed(t)
        cur=loss(y)
        b0=max(prev,cur)
        prev=cur
        z,w=err(c,scale*G(t))
        base+=b0
        add+=2*(r*z+up(b0)*w)
        tail+=z*z+w*w
    out=dict(main=J*base/n,cross=J*add/n,error2=J*tail/n,upper=J*(base+add+tail)/n)
    return {k:show(v) for k,v in out.items()}
def run():
    values=[(F(a,100),F(1),p) for a,p in ((45,1),(30,1),(55,2),(70,2),(0,1),(90,3))]
    return dict(visible=show(visible()),unprojected=show(V),visible_U=show(O),
              prices={s:{k:show(v) for k,v in cost_terms(s).items()} for s in 'AB'},
              trials={s:[dict(start=str(a),end=str(b),power=p,**certified(s,a,b,p)) for a,b,p in values] for s in 'AB'})
if __name__=='__main__':print(json.dumps(run(),indent=2))

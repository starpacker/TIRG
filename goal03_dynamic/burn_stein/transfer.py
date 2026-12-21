"""Stein costs on the existing common coupling, no trajectories."""
from pathlib import Path
from fractions import Fraction as F
from math import ceil
import sys,json
from diagonal import verify
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'u_project'))
import bound as u
import coupled as c
from weighted import certify_gradient
assert __debug__
alpha=F('.66871')
R=c.R
order=range(2,15,2)
prior_s=c.read('u_project/checked.json')['order']
prior_m=c.read('stein_perp/checked.json')
prior_g=c.read('stein_perp/weighted.json')

def constants(p,t):
    h=F(c.sign[str(p)]['HS'])**2
    return h,u.noise(p,F(1),t)-h

def field(p,t):
    a,b=constants(p,t)
    zeta=F(p-2,p)
    def adequate(x):
        return x*x+x**4/24>=R*x+a+b and alpha*x*x>=zeta*b*t
    l,h=0,2*10**10
    while h-l>1:
        m=(l+h)//2
        if adequate(F(m,10**10)):h=m
        else:l=m
    v=F(h,10**10)
    assert adequate(v)
    return v

def gradient(p,t):
    a,b=constants(p,t)
    beta=F(p-2,p)
    gamma=F(p-1,p)
    # Only the tangency point is proposed in floating point.
    l=1/81;h=100.
    for _ in range(75):
        x=(l+h)/2
        f=float(a)*x**float(beta)+float(b)*(x+float(t))**float(beta)
        g=float(R)*x**float(gamma)
        y=(g+(g*g+4*f*(x+float(alpha)))**.5)/(2*(x+float(alpha)))
        rhs=beta*(float(a)*x**float(beta-1)+float(b)*(x+float(t))**float(beta-1))+gamma*y*float(R)*x**float(gamma-1)
        if rhs>y*y:l=x
        else:h=x
    x=max(F(1,81),F(ceil(h*10**9),10**9))
    def tangent(x,r,k):
        # Majorant of (z+k)^(r/p).
        co=c.up((x+k)**r,p)
        return co*(1-F(r,p)*x/(x+k)),co*F(r,p)/(x+k)
    P=tangent(x,p-2,0)
    Q=tangent(x,p-2,t)
    L=tangent(x,p-1,0)
    def safe(y):
        intercept=alpha*y*y-a*P[0]-b*Q[0]-R*y*L[0]
        slope=y*y-a*P[1]-b*Q[1]-R*y*L[1]
        return slope>=0 and intercept+slope/81>=0
    l,h=0,2*10**10
    while h-l>1:
        m=(l+h)//2
        if safe(F(m,10**10)):h=m
        else:l=m
    y=F(h,10**10)
    assert safe(y)
    return y,x

def main():
    assert verify()['margin']==str(alpha)
    c.quartic()
    prices={int(j):F(v['R']) for j,v in prior_m['extended'].items()}
    out={}
    for p,tf,tg in zip(order,('0','9','4','3','2.5','2.2','1.9'),('0','.63','.53','.35','.28','.24','.22')):
        root=field(p,F(tf))
        val,x=gradient(p,F(tg))
        s=min(root,F(prior_s[str(p)]['s_root']))
        J=min(val**p,F(c.base[str(p)]['0']['upper']))
        prices[p]=J/9
        out[p]=dict(s=c.show(s),s_trial=c.show(root),gradient=c.show(J),s_old=prior_s[str(p)]['s_root'],
                   tf=tf,tg=tg,point=str(x),J_root=c.show(val))
    for p in order:
        y=prices[p]
        raw={1:dict(moment=c.show(y),gradient=c.show(9*y))}
        if p>2:
            rad=[(F(1),9*alpha,c.noise(p),('diagonal',))]
            var=list(c.candidates(p,'perp'))
            for j in range(2,p//2+1):
                env=c.envelope(p,j,prices)
                z,item=c.certify(p,j,y,rad,var,env)
                z=min(z,F(prior_m['bounds'][str(p)]['steps'][str(j)]['value']))
                if z>=y:
                    raw[j]=dict(moment=c.show(y),gradient=raw[j-1]['gradient'],trial=item)
                    continue
                g=certify_gradient(p,j,y,z,rad,var,env)
                v=min(F(g['bound']),F(prior_g[str(p)][str(j-1)]['bound']))
                y=min(z,v/9)
                raw[j]=dict(moment=c.show(y),gradient=c.show(v),trial=item,gradient_trial=g)
        out[p]['steps']=raw
        out[p]['w']=c.show(c.up(y,p))
    return out
if __name__=='__main__':print(json.dumps(main(),indent=1))

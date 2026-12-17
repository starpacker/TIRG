"""Compose 16 predictable drift prices and a single whole-observable fee."""
from secant import *
from charge import detail

def terms(stop=85,res=6,verbose=False):
    out=[]
    for t in range(48,64):
        r=revised(stop,False,res,age=t)[t%4]
        if verbose:print('age, r',t,r.b,flush=True)
        out.append(r)
    return out

def budget(stop=85):
    loss,hit,tail=clip(24,R('.48'))
    e=reduced(stop,20)
    return loss.b,(hit+e).b

def estimate(r,extra,mv,nx):
    assert len(r)==16 and len(mv)==4
    y=R(0)
    for d,x in zip(r,list(mv)*4):
        y=sqrt((y+d)**2+x)
    return (y*y+nx+extra).b

def result(stop=85,res=6,verbose=False):
    r=terms(stop,res,verbose)
    loss,extra=budget(stop)
    mu=R('.0004406207')-loss
    m=estimate(r,extra,*detail())
    lb=2*(mu/250)**2/m
    if verbose:
        print('loss and combined debit',loss.b,extra.b)
        print('normalized mean, second, KL',mu.a,m.b,lb.a)
    return mu.a,m.b,lb.a

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--stop',type=int,default=85)
    p.add_argument('--res',type=int,default=6)
    t=p.parse_args()
    print('stop,res',t.stop,t.res,flush=True)
    result(t.stop,t.res,True)


"""Joint price using the sharper zero-mode column."""
from joint import *
solo=read('single.json')
def combined2(p,t):
    hs=F(sign[str(p)]['HS'])
    op=F(sign[str(p)]['op'])
    u=powrat(1/(1+9*t),p-2,p)
    return hs**2+(p-2)*(u*op**2+(1-u)*min(op,F(solo[str(p)]['zero']))**2)
def run():
    return {p:row(p,combined2) for p in range(2,15,2)}
if __name__=='__main__':print(json.dumps(run(),indent=2))

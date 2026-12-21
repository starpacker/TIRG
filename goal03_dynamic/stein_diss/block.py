"""Two-channel matrix trace with the independently proved global operator bound."""
from column import *
op_new=read('../stein_op/checked.json')['order']
def matmul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
@lru_cache(None)
def combined3(p,t):
    hs=F(sign[str(p)]['HS'])
    op=min(F(sign[str(p)]['op']),F(op_new[str(p)]['op']))
    u=powrat(1/(1+9*t),p-2,p)
    a=min(op,F(solo[str(p)]['zero']))
    e=F(solo[str(p)]['column_offdiag'])/F('1.439')
    h=e*root(u)*(a+op)
    A=[[a*a,h],[h,u*op*op]]
    W=[[1,0],[0,1]]
    for _ in range(p//2):W=matmul(A,W)
    trial=root(W[0][0]+W[1][1],p//2)
    opp=min(trial,u*op**2+(1-u)*a**2,op**2)
    return hs**2+(p-2)*opp
def run():
    return {p:row(p,combined3) for p in range(2,15,2)}
if __name__=='__main__':print(json.dumps(run(),indent=2))

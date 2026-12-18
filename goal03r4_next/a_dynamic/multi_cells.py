"""Common martingale gate denominator for a movie-centered four-step tilt."""
from cells import F,upper,lower,edges,D,a,b,iv,R,pos,plain,M,B,beta
from functools import lru_cache
eps=F('.005')
width=F('.5')
flat=(195,410,720,1030,1500,1000,3370,3490,8000,6800,19900)
hidden=(380,830,1280,1810,2500,3200,4800,6150,10100,6800,20900)
coef=F('.00099')
C=F('1.76')
mark=F('.30')
assert eps<1 and F(1,4)+eps<F('.37')
def terms(v,w,t,g,change):
    assert 0<=v<w<=1 and 0<t<=F('.00145')
    if change:assert w<=width
    e=eps if change else F(0)
    z=pos(w*w+w+e-g)
    hp=max(pos(1-v*v-g),1+w+e-2*g)
    hm=pos(1-v*v-g)
    dp=8*(2*g-pos(1+w+e-2*g)/2)
    dm=dp if change else 8*(2*g-pos(1+w-2*v*v-2*g)/2)
    if change:assert dp>=F('2.85')
    c=upper(min(F(16,9)*(1-v*v/3)**3,8*w*w*(1+w*w)+(8+16*w*w/3)*t))
    att=min(1,(1-v*v)**2/(1-8*t))
    return z,hp,hm,dp,dm,c,att
@lru_cache(None)
def factors(T):
    return upper(2*T),upper(F('1.55')**2*T*T+beta*B)
def residual(v,w,l,t,g,change):
    # Recompute the actual conditional remainder on both support choices.
    assert a<l<t
    k,q=factors(t)
    z,hp,hm,dp,dm,c,att=terms(v,w,t,g,change)
    core=(c*t+hp*q)**2/dp+(c*t+hm*q)**2/dm
    high=(2*t*z*z+4*z*att*t*t+2*z*hp*k*M)/dp
    y=max(pos(D(v)-(t-a)/(2*b)),(l-a)/(2*b)-D(w))
    slack=b*y*y+l*(D(v)-v*v)+F('.72')*l*l-core-high
    if not change:return slack,slack
    error=upper(F(2))*t*(1-v*v)+F(4,3)*w*t*k+2*t*(k+t)+(F('1.571')*k+2*t)**3/6+M+2*(hp+hm)*q/dp
    gain=coef*lower(mark)*pos((v*lower(F('1.5')*l)-C*coef)*lower(mark)-error)
    return slack,slack+gain
def all_actions(v,w,t,g):
    # Same elimination of 0<=T<=t as gate_pair/curved.py. Reprice e<=.0006.
    z,hp,hm,dp,dm,c,att=terms(v,w,t,g,True)
    alpha=F('1.55')
    pa=((c+alpha*hp)**2+(c+alpha*hm)**2+4*z*att)/dp
    pb=beta*(hp*(hp+c/alpha)+hm*(hm+c/alpha))/dp
    pu=2*z*hp*upper(F(2))/dp
    k=upper(t)
    cap=F('.0006')
    f=2*z*z/dp+t*pos(pa-F('.72'))+pu*cap/(2*k)
    fixed=pos(pb-2)*cap**2/2+pu*cap*k/2
    delta=f-(D(v)-v*v)
    assert D(v)+delta>=0
    cost=fixed+delta*(a+b*(2*(D(w) if delta>0 else D(v))+delta))
    shield=pos(a+2*b*(D(v)+delta)-t)**2/(4*b)
    return cost<=shield
def g_of(r):return F(next(y for x,y in ((625,370),(784,400),(961,450),(1296,500),(1450,550)) if r<=x),1000)
def coarse(r):
    g=g_of(r)
    t=F(r,10**6)
    todo=[(F(0),width)]
    area=F(0);n=0
    while todo:
        v,w=todo.pop()
        if all_actions(v,w,t,g):
            area+=w-v;n+=1
        else:
            assert w-v>F(1,10**6),(g,float(v))
            x=(v+w)/2
            todo.extend([(v,x),(x,w)])
    assert area==width
    print('action cap, gamma, u cells',r,g,n)
def prove(i,enhanced=False):
    l,r=edges[i:i+2]
    g=g_of(r)
    q0=F((hidden if enhanced else flat)[i],10**9)
    todo=[(F(0),u,F(l,10**6),F(r,10**6),0,0,c) for u,c in [(width,True),(F(1),False)]]
    if enhanced:todo=[todo[0],(width,F(1),F(l,10**6),F(r,10**6),0,0,False)]
    area=F(0);n=0
    while todo:
        v,w,L,T,k,j,c=todo.pop()
        if residual(v,w,L,T,g,c)[enhanced]>=q0:
            area+=(w-v)*(T-L);n+=1
            continue
        assert k+j<34,(i,float(v),float(L),float(residual(v,w,L,T,g,c)[enhanced]))
        if k<=j+4:
            x=(v+w)/2
            todo.extend([(v,x,L,T,k+1,j,c),(x,w,L,T,k+1,j,c)])
        else:
            x=(L+T)/2
            todo.extend([(v,w,L,x,k,j+1,c),(v,w,x,T,k,j+1,c)])
    assert area==(1+(0 if enhanced else width))*F(r-l,10**6)
    print(l,r,'gamma',g,'guaranteed 1e-9',(hidden if enhanced else flat)[i],'cells',n,flush=True)
def check():
    assert __debug__
    for r in (625,784,961,1296,1450):coarse(r)
    assert F('1.571')**6>=15 and 5*coef+3*F('.35')*F('.000011')<eps
    assert F(1,2)+F(4)*upper(F('.0029'))+F('.0029')<F('.72')
    assert (1-eps)/((1-eps)**2-F('.72')**2)/2+2/F('2.85')<C
    for i in range(len(flat)):prove(i)
    print('full conditional tilt, including final scalar')
    for i in range(len(flat)):prove(i,True)
if __name__=='__main__':check()

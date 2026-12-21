"""Rational support functions of the same displacement moments."""
from energy import *
sys.path.insert(0,str(here.parent/'tilted_hs'))
import hs
from math import log
read=lambda k:json.loads((here.parent/(k+'.json')).read_bytes())
def params():
    # T0, tilt, beta, L, r
    return [('1',51,'.16',8,'1.1'),('.6',48,'.15',8,'1.1'),
            ('1',51,'.12',6,'1'),('.8',50,'.11',10,'1.1'),('0',0,'0',0,'1')]
@cache
def setup(j):
    T,t,b,L,r=params()[j]
    if L:
        alpha,c=parameters(F(b),F(T),F(r),L)
        risk=tail(F(T),F(t))
    else:
        alpha,c,risk=tr.alpha,F(),F()
    bounds=hs.table2(c,L,risk)
    return alpha,c,L,risk,bounds
@cache
def costs(j,p):
    alpha,c,L,risk,bounds=setup(j)
    a=min(F(tr.c.sign[str(p)]['HS']),F(bounds[p]))**2
    return alpha,c,L,risk,a
def search(p):
    # Real arithmetic used for selecting candidate tangency points only.
    h=2/p;g=1-h
    R=float(tr.R)
    best={}
    for j in range(len(params())):
        al,c,L,risk,a=costs(j,p)
        C=float(c*L/9)
        a=float(a)
        for l in [*range(0,26),28,30,32,35,40,45,50,60,70,80,100,120,160]:
            t=l/10
            b=float(matrix(p,c,L,risk,F(l,10)))
            for z in [0.]+[10**(i/21) for i in range(-60,40)]:
                D=a*(1+C*z)**g+b*(1+t*z)**g
                d=1+float(al)*z
                x=(R+(R*R+4*d*D)**.5)/(2*d)
                v=a*(1+C*z)**(-h)
                w=b*(1+t*z)**(-h)
                A=1-g*(v+w)/x**2-(1-1/p)*R/x
                B=float(al)-g*(v*C+w*t)/x**2
                if min(A,B)<1e-7:continue
                H=h*x**(p-2)*D+R*x**(p-1)/p
                u,v=log(A/H),log(B/H)
                for i in range(25):
                    s=u+(v-u)*i/24
                    if i not in best or s>best[i][0]:best[i]=s,j,l,round(x*10**10),round(z*10**10)
    return sorted(set(r[1:] for r in best.values()))
def run():
    assert tr.verify()['margin']==str(tr.alpha)
    prior=read('strong_angular/supports')
    data={}
    if '--propose' not in sys.argv:raw=read('tilted/params')
    for p in range(4,16,2):
        cues=search(p) if '--propose' in sys.argv else raw[str(p)]
        if '--propose' in sys.argv:
            data[p]=cues
            continue
        rows=[]
        for j,l,k,u in cues:
            alpha,c,L,risk,a=costs(j,p)
            t=F(l,10)
            x=F(k,10**10)
            z=F(u,10**10)
            b=matrix(p,c,L,risk,t)
            X,Y=support(p,alpha,c*L/9,a,b,t,x,z)
            rows.append([j,l,k,str(X),str(Y)])
        old=prior[str(p)]
        info={}
        for label,i in [('s',3),('J',4)]:
            previous=min(F(v[i]) for v in old)
            best=min(F(v[i]) for v in rows)
            info[label]=dict(prior=text(up(previous,p)),new=text(up(best,p)))
        data[p]=dict(summary=info,rows=rows)
    if '--propose' not in sys.argv:
        for j in range(len(params())):
            alpha,c,L,risk,bounds=setup(j)
            data['set'+str(j)]=dict(alpha=str(alpha),c=str(c),L=L,risk=str(risk),
                values={p:[text(bounds[p]),text(column(p,c,L,risk))] for p in range(4,16,2)})
    return data
if __name__=='__main__':print(json.dumps(run(),indent=1))

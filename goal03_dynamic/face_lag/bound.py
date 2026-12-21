"""Fixed controls. Optionally replace a fraction of each row by its common boundary."""
from project import *
comb=module("free_mean/combine")
assert comb.m is m
def theta(t,face):
    v,e=face
    fraction=int(t['kind']=='t_high')
    mass=sum(map(abs,v.values()))/380+e/2
    num=sum(abs(z)*(a+1+fraction*(b+1)) for (a,b),z in v.items())/(380*21)+e/2
    assert 0<=num<=mass
    return mass,num

def iterate(u,n,t,V,d,pr,w):
    i,j=t['pair']
    ag=F(d['pairs'][n]['gradient'])
    def prior(offset):
        return sum(map(F,pr['pairs'][n+offset].values()))
    if w is None:
        terms=u.average(t)
        return V*prior(0),V*(sum(terms)+ag)
    v,z=theta(t,w[0])
    lo=u.process(t,w=F())
    hi=u.process(t)
    if len(w)==1:
        assert v<=V
        av,az=v,z
        baseline=V*prior(0)
        sg=F()
    else:
        assert len(w)==3
        av,az=theta(t,w[2])
        y,_=theta(t,w[1])
        baseline=v*prior(0)+y*prior(344)+av*prior(688)
        sg=y*F(load('linked_lag/prices')[str(n)]['parts'][-1])
    f=(av-az)*sum(lo[:-1])+az*sum(hi[:-1])
    inner=(v-z)*lo[-1]+z*hi[-1]
    return baseline,f+inner+av*ag+sg

def budgets(d):
    base=load('free_mean/early')
    cut=load('common_mass/early')
    table={}
    grad={}
    ctr={}
    for i in order:
        ctr[i]=F(base[i]['center'])
        for p in range(4):
            row=d['labels'][i+str(p)]
            assert ctr[i]==F(cut[i]['center'])==F(row['center'])
            a,b=[r[i]['rows'][p] for r in (base,cut)]
            table[i,p]=(F(a['force']),F(b['force']))
            grad[i,p]=min(F(a['gradient']),F(b['gradient']))
    return table,grad,ctr

def prepare(d,params):
    _,pr=configure(d,True)
    tab,g,cent=budgets(d)
    u=module("tilted_dual/bound").install()
    u.data=d
    # Transfer the boundary separately, retaining the integrated source charges.
    u.boundary=lambda j,T:F()
    controls=defaultdict(F,{k:F(v,m.scale) for k,v in params.items()})
    controls['']=F(1)
    origin=defaultdict(list)
    for w,mid,a,kind in m.relation(pr):
        if kind!='ibp':continue
        i,p,r=comb.coord(a)
        assert len(origin[i,p])==r and mid*21==cent[i]
        origin[i,p].append(m.dot(controls,a))
    assert len(origin)==12 and all(len(v)==21 for v in origin.values())
    base=[]
    for n,(t,c,e,b) in enumerate(blocks(pr,params)):
        i,j=t['pair']
        prev,new=iterate(u,n,t,F(t['variation'][1]),d,pr,b)
        maps={(j,p):[floor(2*q[i]*v) for v in z] for p,z in c.items()}
        err=(2*q[i]*e+F(len(c),10**36))*max(tab[j,p][0]+abs(cent[j]) for p in c)
        base.append((prev,up(new+err),maps,err))
    assert len(base)==344
    return origin,base,tab,g,cent

def propose(tables):
    # Only the integral certificate after rational substitution has evidential use.
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix,eye,vstack,hstack
    import numpy as np
    origin,base,tab,g,cent=tables
    I,J,V=[],[],[]
    rhs=[]
    obj=[]
    for p in range(4):
        for n in range(21):
            aa=344+2*(21*p+n)
            for i in order:
                Y=[(aa,1)] if i=='a' else [(aa+1,1)] if i=='c' else [(aa,-1),(aa+1,-1)]
                r,s=tab[i,p]
                for a,b in Y:
                    I.extend([len(rhs),len(rhs)+1])
                    J.extend([a,a]);V.extend([-b,b])
                for l,(_,__,moves,e) in enumerate(base):
                    v=moves.get((i,p))
                    if v is not None:
                        I.append(len(rhs));J.append(l);V.append(float(v[n])*1.e6)
                rhs.extend([-float(origin[i,p][n])*1.e6,0.])
                obj.extend([float(r)/21,float(s)/21])
    W=coo_matrix((V,(I,J)),shape=(len(rhs),344+2*84)).tocsr()
    A=hstack([vstack([W,-W]),vstack([-eye(len(rhs))]*2)]).tocsr()
    cost=np.r_[[float(y-x)*1.e6 for x,y,_,__ in base],np.zeros(168),obj]
    sol=linprog(cost,A_ub=A,b_ub=np.r_[rhs,-np.array(rhs)],method='highs-ipm',
                bounds=[(0,1)]*344+[(None,None)]*168+[(0,None)]*len(rhs))
    assert sol.success
    return [max(0,min(10**12,round(x*1.e12))) for x in sol.x[:344]]

def replay(tables,alpha,d,params,M=8):
    origin,base,tab,g,cent=tables
    acc={k:v.copy() for k,v in origin.items()}
    oldpairs=newpairs=errors=F()
    for v,(x,y,moves,e) in zip(alpha,base,strict=True):
        a=F(v,10**12)
        assert 0<=a<=1
        oldpairs+=x
        newpairs+=x+a*(y-x)
        errors+=a*e
        for key,vec in moves.items():
            acc[key]=[w+a*z for w,z in zip(acc[key],vec,strict=True)]
    def mass(table,z,p):
        return sum(comb.minimum(table,p,row) for block in zip(*(sub.dyadic(z[i,p],M) for i in order),strict=True)
                   for row in zip(*block,strict=True))/(M*21)
    old=comb.cost(d)
    oldfee=sum(mass(old,origin,p) for p in range(4))
    newfee=sum(mass(tab,acc,p) for p in range(4))
    gradient=sum(g[i,p]*sum(abs(a) for block in sub.dyadic(w,M) for a in block) for (i,p),w in origin.items())/(M*21)
    def center(z):return sum(cent[i]*sum(x)/21 for (i,p),x in z.items())
    before=center(origin)
    after=center(acc)
    start=load('free_mean/combined')['new']
    assert F(start['reduced'])-F(1,10**20)<oldfee<=F(start['reduced'])
    prior=F(start['sector_upper'])
    final=prior-oldfee-oldpairs-abs(before)+newfee+newpairs+gradient+abs(after)
    return {k:m.out(x) for k,x in dict(prior=prior,pairs_old=oldpairs,pairs_new=newpairs,projection_error=errors,
               common_old=oldfee,force_new=newfee,gradient=gradient,center_old=abs(before),center_new=abs(after),
               sector_upper=final).items()}
def run():
    d=load('free_mean/prices')
    params=load('free_mean/controls')
    tables=prepare(d,params)
    if '--propose' in sys.argv:return propose(tables)
    a=load('face_lag/alpha')
    return dict(active=sum(x>0 for x in a),full=replay(tables,a,d,params),
                no_transfer=replay(tables,[0]*344,d,params),all_rows=replay(tables,[10**12]*344,d,params))
if __name__=='__main__':print(json.dumps(run(),indent=1))

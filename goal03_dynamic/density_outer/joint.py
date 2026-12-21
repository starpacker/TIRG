"""Affine + dual transfer along ten Wick polynomials and the actual selected source."""
from center import *
def assemble(space,scratch,solve,start=None):
    A=rows();D=lowrows()
    rows0=A|D
    assert len(rows0)==len(A)+len(D)
    if start:
        zs,U0,e0,c0,C0=start(space,scratch,rows0)
    else:
        zs,U0,e0,c0=old_residual(scratch,rows0)
        C0=columns(space,rows0)
    assert len(zs)==len(rows0)
    step=0 if start else 10
    k=F(step,100)
    Y,u,L=linear(step)
    A0,T,F0,dF,L1,B,err=metric2(k,L,D,zs,C0)
    z1={k:v for k,v in zs.items() if k in A}
    direct=sum(F(rt(A[key][5])+int(z*A[key][8]*diag(A[key][3],k)>0),P)*F(z*A[key][8],amp)/diag(A[key][3],k)for key,z in z1.items())
    crossgap=sum(abs(F(z,amp)/diag(A[key][3],k))/P for key,z in z1.items())
    ac=dot(A,C0)['new'+str(step)]
    eff=Counter()
    for n in (9,10):eff.update(ac[n][1])
    U1=eff['low']+eff['high']
    c1=add(ac[9][0],ac[10][0])
    e1=ebound(eff['high']-eff['low'],len(A))
    U2=F(1)/F('2.88')
    c2=empty(space)
    e2=ebound(U2,1)
    x0=read('density_reprice/solution')
    xs=read('density_outer/solution')
    j=list(plans()).index('new'+str(step))*2
    x1=add(xs[j],xs[j+1])
    x2=read('density_outer/empty')
    if start:
        x3=propose(space,[c0]+B) if solve else read('density_outer/zero_solution')
        x0=x3[0]
    else:
        x3=propose(space,B) if solve else read('density_outer/low_solution')
    Xs=[x0,x1,x2]+(x3[1:]if start else x3)
    ys=exact_mv(space,Xs)
    assert len(Xs)==len(ys)==13
    V=np.zeros((13,13),dtype=object)
    V[0,0]=U0;V[0,1]=V[1,0]=direct
    V[1,1]=U1;V[2,2]=U2;V[3:,3:]=A0
    V[3:,0]=V[0,3:]=F0
    G=np.asarray([[inner(x,y)for x in Xs]for y in ys],dtype=object)
    assert np.array_equal(G,G.T)
    e0s=F(read('density_reprice/checked')['amplitude_error'])
    e1s=F(system()['sigma'])*sqrt(eff['err'])
    ec=np.array([e0,e1,e2]+err,dtype=object)+np.array([errs(c,y)for c,y in zip([c0,c1,c2]+B,ys)],dtype=object)
    T0=np.zeros_like(V)
    T0[3:,3:]=T
    T0[1,1]=sum(x[5]for x in A.values())
    dp=np.array([F(),F(),F(1)]+list(L1),dtype=object)
    assert all(x>=0 for x in ec)
    return dict(V=V,G=G,T=T0,dp=dp,ec=ec,e0=e0s,e1=e1s,err=dF,crossgap=crossgap,Y=Y,u=u),x3
def proposal(c,options,mask=(1,1)):
    # c = +1 for infimum, -1 for supremum.
    V,G,T,dp,Y,u=[options[n] for n in ('V','G','T','dp','Y','u')]
    M=np.asarray(V+G,dtype=float)
    T=np.asarray(T,dtype=float)/float(u)
    f=np.zeros(13)
    f[:2]=mask
    m=(M+T)[1:,1:]
    L=np.asarray(dp[1:],dtype=float)
    L[2:]*=-1
    w0=np.linalg.solve(m,M[1:]@f)
    wt=np.linalg.solve(m,L)
    s=np.sqrt((f@M@f-w0@m@w0)/(float(Y)-wt@L))
    v=w0+c*s*wt
    return [round(t*10**12)for t in map(float,v)]
def price2(options,vector,mask=(1,1),hasP=True):
    V,G,T,dp,Y,u,ec,err=[options[n]for n in ('V','G','T','dp','Y','u','ec','err')]
    f=np.zeros(13,dtype=object)
    f[:2]=list(mask)
    assert len(vector)==12 and all(type(x)==int for x in vector)
    w=np.array([F()]+[F(j,10**12)for j in vector],dtype=object)
    t=f-w
    d=t@V@t+2*abs(t[0])*(np.abs(t[3:])@err)
    # The selected/old raw term is upper-rounded. Enclose its lower end for opposite signs.
    d+=2*max(0,-t[0]*t[1])*options['crossgap']
    r=upper(t@G@t,np.abs(t)@ec)
    sq=w@T@w/u
    a=w[2]-dp[3:]@w[3:]
    charge=sqrt(Y*(d+r+sq))+mask[0]*options['e0']+mask[1]*options['e1']
    return a-charge,a+charge,dict(shift=up(a),raw=up(d),inverse=up(r),P=up(sq),radius=up(charge))
def lower(q):
    t=-q
    return '-'+up(t) if t>=0 else str((10**15*q//1)/F(10**15))
def run(space,scratch,solve,start=None):
    opt,x=assemble(space,scratch,solve,start)
    trial={}if solve else read('density_outer/zero_centers'if start else 'density_outer/centers')
    ans={}
    for tag,mask in [('combined',(1,1)),('selected',(0,1)),('old',(1,0))]:
        if solve:trial[tag]=[proposal(c,opt,mask)for c in (1,-1)]
        lo,_,first=price2(opt,trial[tag][0],mask)
        _,hi,last=price2(opt,trial[tag][1],mask)
        nominal=price2(opt,[0]*12,mask)[1]
        ans[tag]=dict(lower=lower(lo),upper=up(hi),lower_proof=first,upper_proof=last,unshifted=up(nominal))
    ans['budget']=up(opt['Y'])
    return ans,x,trial
if __name__=='__main__':
    solve='--solve'in sys.argv
    result,x,vec=run(Path(sys.argv[1]),Path(sys.argv[2]),solve)
    print(json.dumps(result,indent=1))
    if '--write'in sys.argv:
        for name,d in [('low_solution',x),('centers',vec),('joint',result)]:
            with (here/(name+'.json')).open('x',encoding='ascii')as f:json.dump(d,f,indent=1 if name!='low_solution'else None);f.write('\n')
    else:assert result==read('density_outer/joint')

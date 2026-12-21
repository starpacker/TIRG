"""Exact two-column Fenchel improvement. Both source and adjoint use the same form."""
from boost import *
from math import isqrt,ceil
def root(x):return F(isqrt((x*10**50)//1)+1,10**25)
def up(x):
    i=ceil(x*10**18)
    return ('-'if i<0 else '')+str(abs(i)//10**18)+'.'+str(abs(i)%10**18).zfill(18)
def lo(x):return ('-'+up(-x)if x<0 else up(x-F(1,10**18)))
def calc(space):
    H=read('density_adjoint_boost/columns')
    N=np.zeros((2,2),dtype=object)
    V=np.zeros((2,2),dtype=object)
    for j,a,b,c in H['bins']:
        t=np.array([[F(a,T**2),F(b,T**2)],[F(b,T**2),F(c,T**2)]],dtype=object)
        N+=t*penalty(j)
        V+=t
    P=np.array(read('density_adjoint_boost/weights'),dtype=object)/F(10**12)
    v=trial().T.tolist()
    y=read('density_adjoint_boost/proposal')
    Y=s.exact_mv(space,v+y)
    A=np.array(v+y,dtype=object)
    Z=np.array(Y,dtype=object)
    coef=A@Z.T/F(X**2*Q)
    assert np.array_equal(coef,coef.T)
    hand=np.concatenate((np.eye(2,dtype=int),-P.T),axis=1)
    B=hand@coef@hand.T
    total=B+P.T@N@P
    floor=F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])
    form=read('density_union/form')
    assert F(read('density_union/join')['alpha'])==alpha
    k=F('43.27802432937124')/144
    d={key:F(u)for key,(l,u)in form['direct'].items()}
    src=read('density_union/inverse')['table']
    dx=np.array([F(src['R']['residual']),sum(F(src[j]['residual'])for j in ('A','9','10'))+d['dA']+d['dZ']],dtype=object)
    dy=[]
    for j,(a,b)in enumerate(zip(H['vectors'],Y[2:])):
        lin=root(F(sum((i*(X//T)-v)**2 for i,v in zip(a,b)),(X*Q)**2))
        dy.append(lin+root(F(s.meta['entries'])*V[j,j])/Q)
    r=(dx+np.abs(P).T@np.array(dy,dtype=object))*root(1/floor)
    pad=[root(B[j,j])for j in range(2)]
    p=F(read('density_adjoint4/bound')['direct'])+total[0,0]+2*pad[0]*r[0]+r[0]**2
    q=d['AA']+d['ZZ']+d['ZZ_error']+2*(d['AZ']+d['AZ_error'])+total[1,1]+2*pad[1]*r[1]+r[1]**2
    delta=F(1,10**22)
    mixed=d['RA']+total[0,1]
    err=d['RA_error']+delta+pad[0]*r[1]+pad[1]*r[0]+r[0]*r[1]
    center=d['gA']+mixed/(2*k)
    radius=d['gA_error']+delta+(root(p*q)+err)/(2*k)
    return dict(shift=up(center),radius=up(radius),interval=[lo(center-radius),up(center+radius)],
        adjoint=up(p),target=up(q),mixed=[lo(mixed-err),up(mixed+err)],inverse_norm_error=[up(x)for x in r],
        credit=[[lo(coef[i,j]-total[i,j])for j in range(2)]for i in range(2)])
if __name__=='__main__':
    result=calc(Path(sys.argv[1]))
    print(json.dumps(result,indent=1))
    if '--store'in sys.argv:
        with (here/'checked.json').open('x',encoding='ascii')as f:json.dump(result,f,indent=1);f.write('\n')
    else:assert result==read('density_adjoint_boost/checked')

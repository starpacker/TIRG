"""Conditionally re-evaluate Bernstein control prices with perturbed Gram and occupation masses."""
from norms3 import *
from beta3 import Beta
from ast import literal_eval
from fractions import Fraction
from controls import bound_ap
import pweight,fockbound
src=read(base3.parent/'density_time_guard'/'vertex.json')
Vmax={literal_eval(k):sqrt(float(Fraction(t))) for k,t in src['coeff'].items()}
@cache
def op3(n,a,b):
    return Vmax[a,b]*sqrt(factorial(n)*factorial(n-a+b))/factorial(n-a)
@cache
def timeop(n):
    # Maximum coefficient of absolute 18 by 18 Volterra convolution.
    N=Time(18);ra=9000*np.arange(64)+2974*n
    return np.amax(np.abs(op_series(N,ra)),axis=0)+1.e-11
@cache
def source(E):
    X=read(base3/'nodes.json')[code(E)]['norms']
    return {j:np.asarray(v)*1.000001 for j,v in X.items()}
def bound(E,T,n):
    if n<6:return abs(T)@source(E)['3'][n]
    U=source(E)['2']
    high=sum(op3(j,1,n-j+1)*U[j]for j in (4,5)if n-j<=2)
    return abs(T)@timeop(n)@high
def changed(E,T,rel):
    raw=read(site/'counted.json')[code(E)]
    S=needed(E)
    M=emission(E)
    pos=abs(T)
    R={n:bound(E,T,n)for n in range(4,8)}
    def inflate(A):
        V=evaluate(T,A)
        d=pos@np.sqrt(np.maximum(0.,np.diag(A)))
        return V+rel*1.e-9*d*d
    cov={}
    for ns,series in raw.items():
        n=int(ns)
        cov[n]={}
        for label in series[0]:
            h=literal_eval(label)
            if n<6:value=sum(np.sqrt(inflate(v[label]))for v in series)
            else:
                parts=[(4,3),(5,2)]if n==6 else[(5,3)]
                value=np.zeros(len(T))
                for (m,j),v in zip(parts,series):
                    B=pos@timeop(n)@(op3(m,1,j)*source(E)['2'][m])
                    value+=np.sqrt(evaluate(T,v[label])+rel*2.e-8*(n**len(h))*B**2)
            cov[n][h]=value**2
    for n in (6,7):
        if n==7 and code(E)=='dac':continue
        cov[n][()]=evaluate(T,read(site0/(code(E)+str(n)+'.json'))['input'])+rel*2.e-8*R[n]**2
    Z={h:np.zeros((10,len(T)))for h in S}
    for (n,a,b),block in classes(E).items():
        m=n-a+b
        C=M[a,b]
        err=2.e-8
        v=inflate(block)if n<6 else evaluate(T,block)+rel*err*(R[n]*op3(n,a,b))**2
        Z[()][m]+=np.sqrt(v)
        pref=factorial(a)*factorial(m)/factorial(n-a)
        for h in S:
            if not h:continue
            val=np.minimum(pref*comb(n,a)*cov[n][()]*C[h][1],v*C[h][2])
            for js in subsets(len(h))[1:]:
                rest=tuple(h[j]for j in range(len(h))if j not in js)
                prior=tuple(h[j]for j in js)
                val+=pref*comb(n-len(prior),a)*cov[n][prior]*C[rest][0]
            Z[h][m]+=np.sqrt(val)
    return Z
def run(cells=4,rel=1.):
    rows={}
    old=read(root3/f'beta{cells}.json')
    defect={}
    for E in selected():
        U,tail,err=nodes(E,cells)
        assert cells==4 and max(bound_ap(E).values())<.001
        T=np.vstack([v.reshape(-1,18)for v in U.values()]+[np.eye(18)])
        X=changed(E,T,rel)
        for j,t in enumerate(U):
            a=slice(j*cells*37,(j+1)*cells*37)
            Z={h:v[:,a]for h,v in X.items()}
            i,s,k=key(t.replace('-','/'))
            raw=raw_rows(E,Z,s)
            account=Beta(i,s,k,Z[()]**2,raw,cells,36)
            R={h:v[:,-18:]for h,v in X.items()}
            extra=step(E,t,R,np.full(18,.001),np.ones(18));extra[3]=0.
            defect[t]=extra.tolist()
            rows[t]=(reprice_shift(account,scalar(i))+extra).tolist()
            delta=rows[t][0]-old['rows'][t][0]
            if delta>1e-4:print(t,delta)
        print(code(E),aggregate(rows,lambda _:True)['total'],flush=True)
    best=aggregate(rows,lambda _:True)
    print('increase', best['total']-old['best']['total'],flush=True)
    return dict(rows=rows,best=best,defect=aggregate(defect,lambda _:True))
if __name__=='__main__':
    info=run()
    file=base3/'margin.json'
    if '--store'in sys.argv:
        with file.open('x')as fp:json.dump(info,fp,indent=1);fp.write('\n')
    else:np.testing.assert_allclose(info['best']['matrix'],read(file)['best']['matrix'],rtol=1.e-7)

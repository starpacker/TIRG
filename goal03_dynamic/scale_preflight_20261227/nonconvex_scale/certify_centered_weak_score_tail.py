"""Actual camera weak-score tail via compensated uniform translation and direct p-energy gradient.
Uses original camera and passive law; no external field or new physical protocol.
"""
from certify_physical_weak_score_tail import *
c=F(206,5);z=(0,0,0)
coeff={}
for i in keys:
    for j in keys:
        k=plus(i,j)
        if k in S:coeff[i,j]=(ks[i]+ks[j]-ks[k]-c)/2
mean=-c+sum(coeff[i,tuple(-a for a in i)]*v[i]for i in keys)
a2=sum(w*w*v[i]*v[j]for (i,j),w in coeff.items())
b2c=mean*mean+2*a2
Db2=4*sum(w*w*v[j]for (i,j),w in coeff.items())
qb2=mean*mean+2*sum((1+ks[plus(i,j)])*w*w*v[i]*v[j]for (i,j),w in coeff.items())
t={i:sum(coeff.get((i,j),F())*v[j]for j in keys)for i in keys}
Fb2=2*V*a2+4*sum(v[i]*t[i]**2 for i in keys)+sum(v[i]*(mean+2*t[i])**2 for i in keys)
def centered_score(p):
    # Differentiated Poisson equation / p-energy test on gradient.
    b=lambda r:lp(r,2,b2c)
    G=lambda r:root((r-1)*lp(r,1,Db2)**2+lp(r,2,qb2)**2+lp(r,3,Fb2)**2/2,2)
    a=b(2*p)+G(2*p);g=G(2*p)
    # Exact adapted signed weak response, centered hidden path translation.
    return root(2*(p-1)*T,2)*a*g*(p+2*root((2*p-1)*T/2,2)+F(11,7))
def run():
    pset=[4,8,16,32,64]
    sc={p:centered_score(p)for p in pset};rows=[]
    for E in range(60,351,10):
        f={p:fee(p,E,s)for p,s in sc.items()};p=min(f,key=f.get)
        rows.append(dict(energy=E,reference_tail_upper=float(gamma_tail(E)),best_p=p,tail_norm2_upper=float(f[p]),tail_norm2_upper_decimal_grid=str(F(-(-f[p].numerator*10**60//f[p].denominator),10**60))))
    print('norms',*[float(x)for x in [mean,b2c,Db2,qb2,Fb2]])
    print('score Lp',{p:float(x)for p,x in sc.items()});print(rows)
    out=dict(scope='actual passive weak A score tail, original camera and physical source zero; use exact hidden translation and p-energy gradient; no central/finite-g certificate',c=str(c),gaussian_mean=float(mean),gaussian_b2=float(b2c),gaussian_Db2=float(Db2),gaussian_qb2=float(qb2),gaussian_Fb2=float(Fb2),score_lp_upper={p:float(x)for p,x in sc.items()},rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()

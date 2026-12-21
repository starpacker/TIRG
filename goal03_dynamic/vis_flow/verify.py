"""Independent exact checks of the stationary test and the signed transfer endpoints."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from math import ceil
import sys,subprocess,json
assert __debug__
root=Path(__file__).resolve().parent
def read(name):return json.loads((root.parent/name).read_bytes())
rec=read('vis_flow/visible.json')
old=read('weighted/moments.json')['costs']
fresh=F(read('force_cv/costs.json')['bounds']['4']['cost'])
K={i:9*sum(x*x for x in i) for i in product(range(-3,4),repeat=3) if sum(x*x for x in i)<=9}
q={i:k+F('2.974') for i,k in K.items()}
def orbit(i):return tuple(sorted(map(abs,i)))
o=(0,0,0)
h=F('.824')
sigma=sum(1/t for t in q.values())
e0=sum(K[i]/q[i] for i in K)/50-h*(1+sigma/2)-h**3/6
e1=F('1.974')-(h*h+sigma)/2
f={k:F(2,list(K.values()).count(k)) for k in (9,18,45)}
assert len(K)==123 and f=={9:F(1,3),18:F(1,6),45:F(1,12)}
def upper(x):return F(ceil(x*10**20),10**20)
def test(row,weight):
    assert weight=={int(k):F(v) for k,v in row['weights'].items()}
    data=row['test']
    d={orbit(e['mode']):F(e['value']) for e in data['a']}
    b=F(data['b'])
    s=sum(d[orbit(i)]/q[i] for i in K)
    first=abs(b*(e1-q[o])+2*e0*d[o]-2*h*s)
    residual=first
    gamma=F()
    for i in K:
        c=F()
        for j in K:
            k=tuple(u+v for u,v in zip(i,j))
            if K.get(k) not in weight:continue
            u=((K[i]-K[k])*q[i]+(K[j]-K[k])*q[j])/(50*(q[i]+q[j]+q[k]))
            c+=4*u*u*weight[K[k]]/q[j]
        gamma+=c/(2*q[i])
        rem=c+b*(F(K[i],50)-h/2)+2*d[orbit(i)]*(e1-q[i])-s
        residual=max(residual,abs(rem))
    assert upper(gamma)==F(data['gamma_U2'])
    const=gamma+b*e0+2*e1*s
    assert upper(const)==F(data['gamma_corrected']) and upper(residual)==F(data['residual12'])
    terms=[]
    for label,(cost,eps) in row['adjusted'].items():
        c=data['higher'][label][0] if label!='3' else row['oriented']['upper']
        a={'-2':0,'-4':16,'2':4,'3':9,'n3j2':4,'n3j3':8}[label]
        field=F(old['field']['4'])
        ratio=min(1,(fresh+max(F(),F(eps)-F('.1'))*field)/(F(old['gradient']['4'])+F(eps)*field))
        assert F(cost)**16>=F(c)**16*ratio**a
        m={'-2':8,'-4':0,'2':4,'3':3,'n3j2':4,'n3j3':4}[label]
        terms.append((F(cost),F(eps)*F('.247')**2,m))
    diag=row['mixed']
    for sgn,key in ((1,'upper'),(-1,'lower')):
        r=row[key+'_calc']
        z=F(r['z'])
        assert z>0
        slope=sum(v*m*z**(m-8)/(8*(F('.086788')+e)) for v,e,m in terms)
        offset=sum(v*z**m for v,e,m in terms)-slope*z**8*F('.086788')
        offset+=sum(v*m*z**(m-8)*e*(1-z**8)/(8*(F('.086788')+e)) for v,e,m in terms)
        t=F('.19')/(2*slope)
        assert upper(offset)==F(r['other']) and upper(t)==F(r['t'])
        center=sgn*F(diag['R1_center'][int(sgn==1)])+F(diag['delta_N2_correction'])
        linear=F(diag['intercept'])/(2*t)+t*10**12*F(diag['quadratic'])/2+center*10**6
        assert upper(linear)==F(r['first'])
        assert sgn*upper(sgn*const+offset+linear)==F(row[key])
test(rec['visible'],f)
for k in f:test(rec['shell'][str(k)],{k:F(1)})
for g,row in rec['cross'].items():test(row,{k:v*(v-2*F(g)) for k,v in f.items()})
print('Nine signed observables and eighteen rational endpoints OK')
for name in (('visible','limits') if '--full' in sys.argv else ('limits',)):
    buf=subprocess.check_output([sys.executable,'-B','-X','utf8',str(root/(name+'.py'))])
    assert json.loads(buf)==read('vis_flow/'+name+'.json')
    print(name,'OK')

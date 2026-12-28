"""R5 exact fourth central log moment and original global Taylor upper.
Negative comparator preserved; no data.
"""
from r5_moments import *
P=Path(__file__).parent
R=json.loads((P/'WICK4_R5_EXACT.json').read_text())['rows'];G={F(*q['c']):q['groups']for q in R}
def fourth(z,c):
 b=z['b'];uq=z['uq'];v=sum((F(*w)*b**int(j)*(-uq/24)**(4-int(j))for j,w in G[c].items()),F(0))
 assert v>=z['v2']**2
 return v
def upper4(z,c,t):
 v2,v3=z['v2'],z['v3'];v4=fourth(z,c);M=z['M']-t
 q=I(M);kap=iv.mpf(1)/24 if M==0 else(iv.exp(q)-1-q-q*q/2-q*q*q/6)/(q**4)
 r2=v2+t*t;r3=v3-3*t*v2-t**3;r4=v4-4*t*v3+6*t*t*v2+t**4
 return z['pre']*iv.exp(I(t))*(I(1-t+r2/2+r3/6)+kap*I(r4))
refs=sorted(G);targets=[F(2),F('2.9078145815721927'),F(3)];tab={c:cached(c)for c in refs}
for a in targets:
 if a not in tab:
  d=I(F(1))
  for k in K:d*=I(F(k)+a)
  tab[a]=(None,None,None,None,None,None,d)
out=[]
for a in targets:
 l,c1,t1=max(((lower(moments(c,a,1,tab),t),c,t)for c in refs for t in [F(j,4)for j in range(-12,9)]),key=lambda x:lo(x[0]))
 q,c2,t2=min(((upper4(moments(c,a,2,tab),c,t),c,t)for c in refs for t in [F(j,4)for j in range(-12,9)]),key=lambda x:hi(x[0]))
 rat=q/l**2;z=moments(c2,a,2,tab)
 row=dict(target=str(a),ref1=str(c1),ref2=str(c2),shift1=str(t1),shift2=str(t2),Z_lower=lo(l),second_upper=hi(q),L2_density_upper=hi(iv.sqrt(rat)),CV_upper=hi(iv.sqrt(rat-1)),L4_exact=[fourth(z,c2).numerator,fourth(z,c2).denominator],L4_display=float(fourth(z,c2)),radial_centered_max=float(z['M']))
 out.append(row);print({k:v for k,v in row.items()if k!='L4_exact'},flush=True)
(P/'R5_TAYLOR4.json').write_text(json.dumps(dict(scope='exact fourth moment original radial Taylor comparator; failed tightness, use nested BL instead',rows=out),indent=2)+'\n')

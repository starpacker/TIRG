from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research023/independent.py').read_text()
exec(s.split('M=sum(ceil')[0])
q=list(K.values())
S=lambda n:sum(i**n for i in q)
d0=5240
lo=[F(1)/(i+F('1.685')) for i in q]
def lower(w):return sum(a*b for a,b in zip(w,lo))
def upper(w):return sum(F(a*d[k],K[k]*grid) for a,k in zip(w,K))
A=[i**4 for i in q]
B=[i**7 for i in q]
C=[i**4*(82**3-i**3) for i in q]
assert upper(A)<d0**2
assert 6*(123-lower(q))<34
# covariance D^2 with arbitrary positive quadratic form
def sd(w):return iv.sqrt(2*sum(iv.mpf(int(a))**2/i**2 for a,i in zip(w,q)))
def fl(x):return iv.mpf(x.numerator)/x.denominator
def ratio(w):
 return d0**2+sd(A)*sd(w)/fl(lower(w))
N=2*S(6)+F('1.5')*F('4.168')*S(5)
var=fl(lower(B))**2/ratio(B)/fl(N)
print('var',var)
base=(S(3)-82**3)/iv.mpf(d0)*(1+var/(2*d0**2))
gain=fl(lower(C))/ratio(C)**iv.mpf('1.5')
pos=F(S(2),2)*F('3.33')**2/(F('3.33')*d0+1400)
print(base,gain,float(pos))
# Laplace product <= gamma with scale max; use second order identity
n=S(3)//82**3
rho=1+(1-fl(lower(A))/S(3))+9*2/(n-2)
neg=iv.sqrt(45*34*rho/S(3))*82**2/2
cub=iv.sqrt(iv.sqrt(34*45**3))*(iv.mpf(1)/3+iv.mpf(2)/24)+2*iv.sqrt(iv.mpf('3.37'))
v=base+gain+fl(pos)-neg-cub
print(rho,neg,cub,v,v/(2*iv.sqrt(iv.pi)),iv.mpf('47.685')*iv.sqrt(1000))
assert len([i for i in q if i==46])==24
assert 2*F('3.37')*82**3/2<1400**2
assert iv.exp(iv.mpf('4.168')**2/8)<9
assert v/(2*iv.sqrt(iv.pi))>1514
print((iv.mpf('47.685')-v/(2*iv.sqrt(iv.pi*1000)))/1000)
assert (iv.mpf('47.685')-v/(2*iv.sqrt(iv.pi*1000)))/1000 < -iv.mpf('.000218')

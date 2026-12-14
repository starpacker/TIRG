from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research023/independent.py').read_text().split('M=sum(ceil')[0])
def improved(q,c):
 v=F(c,grid)
 return v-(1-v)**2/(1+F('1.685')/q-v)
for r in [0,4]:
 mu=(F(1,4)+2*sum((9*sum(x*y for x,y in zip(i,j))-r)**2*improved(K[j],d[j])/(K[i]*K[j]) for i,j in product(K,repeat=2) if sub(i,j) in K))/10**7
 print(r,float(mu))

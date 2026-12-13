from pathlib import Path
here=Path(__file__).resolve().parent
source=(here.parent/'research033/run.py').read_text()
src=source.split('  for s in [0,')[0]+'''
  from parity_reference import freq
  q=freq*x
  mu=.2042355-.0000005*dot(q,freq*(1-.0005*freq)*q)
  ell=np.sqrt(.0000000005*dot(freq*(1-.001*freq)*q,freq*(1-.001*freq)*q))
  for i in range(4):rows.append([4*k+i,n,mu[i],ell[i]])
  a=np.where(t,b,a)
  x=np.where(t[:,None,None,None],y,x)
'''
exec(src)
p=np.loadtxt(here.parent/'research043/threshold.csv',delimiter=',')
data=np.array(rows)
out=[]
for i,n,m,l in data:
 for r in p[(p[:,0]==i)&(p[:,1]==n)]:
  out.append([i,n,r[2],r[3],m,l,-m/l,r[10]-m,r[11]-l,-r[10]/r[11]+m/l,-r[10]/r[11]])
out=np.array(out)
np.savetxt(here/'dev.csv',out,delimiter=',')
print(np.quantile(out[:,6:],[0,.5,1],axis=0))
print(out[out[:,-1].argmax()])

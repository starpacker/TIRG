from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
w=np.loadtxt(root/'research039/rows.csv',delimiter=',')
v=np.loadtxt(root/'research040/cost.csv',delimiter=',')
p=np.loadtxt(root/'research033/rows.csv',delimiter=',')
assert (w[:,:3]==v[:,:3]).all()
out=[]
for row,c in zip(w,v):
 i,n,s,t,K,D,V=row
 z=p[(p[:,0]==i)&(p[:,1]==n)&(p[:,2]==0)][0]
 a=np.load(root/'research032'/('base%d.npz'%i))['a'][int(n)]
 even2=.001*a**4*z[4]/8
 e=t*t
 resid=np.expm1(e)-e+even2
 # independent positive series through degree 12
 from math import factorial
 series=sum(e**j/factorial(j) for j in range(2,13))+even2
 assert e<.1 and abs(resid-series)<1e-16
 out.append([i,n,s,K,np.sqrt(resid*c[-1]),K+np.sqrt(resid*c[-1]),c[-2],c[-1]])
out=np.array(out)
np.savetxt(root/'research041/cost.csv',out,delimiter=',')
print(sum(out[:,5]<out[:,6]))
for i in range(8):print(i,out[out[:,0]==i,3:].sum(axis=0)/2)

from estimate import *
idx,A,B=load(5)
x,n,rate,T=edge(idx)
p=np.r_[list(map(len,idx)),np.full(len(x),6)]
data=np.load(out/'tmp2.npz')
h=data['h'];Y=data['Y'];z=data['z']
v5=weights(idx);deg=decode(x);c=forces()
time=.064-np.concatenate([.004*i+.002*(np.polynomial.legendre.leggauss(4)[0]+1) for i in range(16)])
b=8*time
diff=np.sqrt(.0004*5*np.sqrt(76.954)*(np.exp(3*b)-np.exp(45*time))/(24-45))
o=np.sqrt(np.sinh(b))+diff
e=np.sqrt(np.cosh(b)-1)+diff
signal=1.46649856e-6
cost=0
for k,i in [(5,3),(6,2),(6,3)]:
 v=np.zeros_like(p,dtype=float)
 if k==5:v[:len(idx)]=v5[3]*(p[:len(idx)]==5)
 else:v[len(idx):]=n*math.comb(k+i-1,i)*(q[deg]*c[i-2,deg]).sum(1)
 C=np.exp(m*m)
 dyn=np.sqrt(C)*((e if i+k==9 else o)*h)@np.sqrt(Y**2@v)
 stat=np.sqrt((C-1)*(z**2@v)) if i+k==9 else 0
 print(k,i,dyn,stat,(dyn+stat)/signal)
 cost+=(dyn+stat)/signal
print('ratio',cost)

from layout import *
def solve(C,steps):
 b=np.load(here/'index.npz')
 key,m,unit,f,r,w=b['data'].T
 dims=b['dims']
 offs=np.cumsum([0]+list(dims**2))
 # orthogonal projection of rescaled perturbed Gram
 weights=np.sqrt(m/w)
 base=(C*r/36-f)*weights
 mass=unit*m
 def group(v):return np.bincount(key,v)[key]
 den=group(mass/weights**2)
 def aff(X):return X-group((X-base)*mass/weights)/(den*weights)
 X=base.copy()
 for i in range(steps):
  Y=X.copy()
  for a,n in zip(offs,dims):
   A=Y[a:a+n*n].reshape(n,n)
   s,U=np.linalg.eigh(A)
   j=s<(0 if C==162 else .0005)
   if j.any():A+=(U[:,j]*((0 if C==162 else .0005)-s[j]))@U[:,j].T
  P=aff(2*Y-X)
  X+=P-Y
  if i%100==0:
   print(i,abs(P-Y).max(),flush=True)
   if abs(P-Y).max()<.00001:break
 return np.rint(P/weights*10**7).astype(np.int64)
if __name__=='__main__':
 import sys
 Z=solve(int(sys.argv[1]),int(sys.argv[2]))
 np.savez(here/('candidate'+sys.argv[1]+'.npz'),Z=Z)


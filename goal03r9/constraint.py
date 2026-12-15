from tower import *
S,n,t,M,ps=form(4,16)
for b in range(7):
 j=np.flatnonzero(n>b)
 G=S[j][:,j]
 a,z=eigsh(G,k=1,which='LA',tol=1e-7,v0=np.cos(j))
 print(b,len(j),a[0],flush=True)

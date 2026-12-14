from factor import *
idx,A,B=load(5)
x,n,r,T=edge(idx)
u=decode(x)
for label,M in zip('RDE',factors(idx,u)):
 print(label,M.shape,M.nnz,flush=True)
 sparse.save_npz(here/('tmp'+label+'.npz'),M)

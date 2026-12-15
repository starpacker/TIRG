"""Integer Gram check of the archived binary64 residual vectors; no numerical inverse."""
import numpy as np
from pathlib import Path
from fractions import Fraction as F
import itertools as it
def det(A):
 if not len(A):return 1
 return sum((-1)**i*x*det([row[:i]+row[i+1:] for row in A[1:]]) for i,x in enumerate(A[0]))
a=np.load(Path(__file__).with_name('extended.npz'))
x=a['residual'][:,:2].reshape(-1,4)
b=(a['lam'][:2].astype(object)-a['lam'][2:].astype(object)).reshape(-1)
assert len(x)==3892
def scale(t):
 n,d=float(t).as_integer_ratio()
 assert 2**200%d==0
 return n*(2**200//d)
X=[[scale(v) for v in row] for row in x]
B=[scale(t)-scale(u) for t,u in zip(a['lam'][:2].flat,a['lam'][2:].flat)]
for n in (113,114):
 A=[[10000*sum(row[i]*row[j] for row in X)-n*n*B[i]*B[j] for i in range(4)] for j in range(4)]
 print('Gram minus outer product, ratio',n/100,'leading minors signs',[int(np.sign(det([v[:k] for v in A[:k]]))) for k in range(1,5)])
 assert (det(A)>0)==(n==113)
 if n==113:assert all(det([v[:k] for v in A[:k]])>0 for k in range(1,5))
print('price ratio even after both projections >',.95*1.13)

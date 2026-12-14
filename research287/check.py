from pathlib import Path
import math
from mpmath import iv
iv.dps=30
R=iv.mpf
E,O=R('.229'),R('.484')
A=1+E**2
B=O**2
tail=2*R('1.43e-10')**R('.75')
print('diagonal',iv.sqrt(A)+tail,'cross',O+tail)
for n in (16,48,64):
 print(n,n*(n-1)//2*(iv.sqrt(A)+O+2*tail),n*O)
print('cap growth',iv.exp(R('.064')*64))

from bernstein import matrix,shift,split,F,p,movie
import numpy as np
def classify(t,n=0):
 if t.max()<0:return '-'
 if t.min()>0:return '+'
 if t[::6,::6].min()<0<t[::6,::6].max():return 'X'
 if n==12:return '?'
 a,b=split(t)
 f=classify(a.T,n+1)
 if f=='X':return f
 g=classify(b.T,n+1)
 if g=='X':return g
 if '?' in (f,g):return '?'
 return f if f==g else 'X'
X=matrix(F(3));Y=matrix(p)
for k in range(8):
 z=movie(k)
 s=''.join(classify(X@shift(t)@Y.T) if flag else 'r' for flag,t in zip(z['take'],z['A']))
 print(k,s,*(s.count(c) for c in '-+X?r'))

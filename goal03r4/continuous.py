"""031 mixed entropy as a clock bound only. No averaging of camera B."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research031'))
from entropy import *
s=90
d=delta(s,4)
c=1/Q(s)+Q('.00024')
acc=rev=Q(0)
for i in range(1,65):
 n=Q(i)
 Z=gap(n)+Q('1.01')*n*d+Q('.01')*m*n+101*Q('6.08')*b(n)
 D=(Z+Q('1.01')*c*acc)/(1-Q('1.01')*c)
 assert D<Q('.02')
 acc+=D
 if i>48:rev+=D
A=64*(m+d)+c*acc
B=64*(m+d)+c*(rev+48*D)
common=Q('6.08')*b(Q(64))
x=(I.sqrt(A)+I.sqrt(common))**2
y=(I.sqrt(B)+I.sqrt(common))**2
print('mixed D forward clock backward clock common',D,A,B,common)
print('physical B forward, reverse, optimized entropy',x,y,(I.sqrt(x)+I.sqrt(y))**2)
assert (I.sqrt(x)+I.sqrt(y))**2<Q('.14')

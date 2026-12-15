"""Interval recomputation. Inherits the 023, 273, 306, 308, 340 inputs."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'goal03r2'))
from marginal import probs,iv,R,radius,logtail,root
import csv
e=[R(x) for x in ('.09515','.19150','.29125','.42132')]
raw=(root/'research308/fix.txt').read_text(encoding='utf-16')
for j,s in enumerate(raw.splitlines()[2:6]):
    assert int(s.split()[0])==16*(j+1) and R(s.split(',')[1].split(']')[0])<e[j]
k,f,b=map(int,list(csv.reader(open(root/'research340/cost.csv')))[-1])
assert k==4675 and max(f,b)<15*10**22
def hit(t,r):
    assert -iv.log(r)>t
    return iv.exp(-(iv.sqrt(-iv.log(r))-iv.sqrt(t))**2)
m=R('.001771')
sd=iv.sqrt(R('2.413e-7'))
extra=R('1.5e-9')
a=extra+sum(16*(m+sd*c)+3*hit(3,probs[30]) for c in e)
b=extra+64*(m+sd*e[-1])+3*hit(3,probs[30])
print('L, B, full upper',a,b,2*(a+b))
h0,loss=logtail()
t=R(11)
h=R(131)
alpha=(h-4*t)/(8*t)
tail=loss+(h0-h)*hit(t,2*probs[110])+iv.exp(-alpha*h+4*t*alpha*(alpha+1))/alpha
print('H, tail',h,tail)
j=R('.999')
edge=iv.log(3)/2+(j-R('.5'))*262
assert edge>h and edge>j*iv.log((1+j)/(1-j))
for step in (2,1):
    d=radius(54,step)
    print('A' if step==2 else 'B','lower, upper fee',d*(iv.log(3)+R(4)/3),262*d+tail)

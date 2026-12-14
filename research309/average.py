from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research297/cost.py').read_text().split('def herm')[0].replace("**(n//2)","**(R(n)/2)"))
for n in [4,6,8,10,12,14]:
 j=n+1
 C=1/(2*iv.sqrt(math.factorial(j)*(1-R('.128')/(j+1))))
 cost=64*C*(moment(j)+R('.422')*iv.sqrt(moment(2*j)))
 print(n,cost.b,(cost+R('1.459e-10')).b)

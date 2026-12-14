import math
def run(b,j,step=.0001):
 a=r=0
 while b>0 and a<9.56:
  u=.9352*b-b*b;v=b+.9514*a-2*a*b
  aa=a-2*step*(a-a*a-u*j*j)
  bb=b-2*step*(2*j*u+v)
  r+=step*(122*a+6372*b)
  a,b=aa,bb
 if a>=9.56:return 1e6
 return (r-61*math.log(1-a/9.5626)+23)
for b in [.25,.3,.35,.4,.45,.5,.55,.6,.65]:
 print(b,min((round(run(b,j)*2/b,3),j) for j in range(10,51)))

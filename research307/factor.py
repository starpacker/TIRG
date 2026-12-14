from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research306/check.py').read_text().split('L=R(8)')[0])
def factor(j,p):
 if not j:return R(1)
 a=R(0);r=R(1);v=R(0)
 power=R('.5')-1/R(p)
 for k in table:
  b=R(k)/10
  v+=r**power*iv.sqrt(((2*b)**j-(2*a)**j)/math.factorial(j))
  a=b;r=table[k]
 y=R('1.1')
 assert 64*power>R(j)/2
 v+=R('7.62e-50')**power*iv.sqrt((28*y)**j/math.factorial(j))/(1-y**(R(j)/2-64*power))
 return v
for j in range(21):
 print(j,*[math.ceil(float(factor(j,p).b)*1e11+1)/1e11 for p in [4,8,16]])

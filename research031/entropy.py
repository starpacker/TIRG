from mpmath import iv as I
Q=I.mpf;I.dps=40
m=Q('.000466');v=Q('3.8e-8');k=Q('4.977e-6')
U=Q('4.17');w=Q('3.37');a=Q('2.28')
sig=I.sqrt(v)+Q('4e-7')*(I.sqrt(105)*U**2+Q('3.36')**2)
assert sig<Q('.000272') and U**2/8<Q('2.18')
assert Q('1.2')*(Q('.45')+Q('.00133'))+Q('9.6e-6')*5000<Q('.6')
assert Q('1.5e-6')*547**2<Q('.45')
assert Q('1.2')*Q('1.5e-6')*547**2*I.exp(52-Q('.15')*547)+Q('.00024')*I.exp(Q('2.18')-200)<Q('1e-12')
def delta(s,N):
 h=Q('.028');sigma=Q('.000272')
 r=(I.exp(s*h)-1-s*h)*sigma**2/(s*h**2)
 for i in range(28*N,600*N):
  x=Q(i)/(1000*N)
  y=Q('.713')*x-Q('.00133')
  assert y>Q('12.4')**4/10**7
  p=I.exp(-((10**7*y)**Q('.25')-Q('12.4'))**2/7)+I.exp(Q('2.18')-600*x)
  r+=p*(I.exp(s*(x+Q(1)/(1000*N)))-1)/(1000*N)
 return r+Q('1e-12')
def b(n):return (a/1000)**4*n**5/(5*16000)
def gap(n):
 L=I.sqrt(m*m+v)*n
 B=Q('4.26')*b(n)
 M=I.sqrt(2*w*b(n))
 C=2*I.sqrt(I.sqrt(m*m+v)*Q('4.26')/16000)*(a/1000)**2*n**3/3
 return (L+B+M)*I.sqrt(k)*n/2+I.sqrt(2*m*n)*C
def calc(s,d):
 c=1/Q(s)+Q('.00024')
 def G(n):
  return gap(n)+Q('1.01')*n*d+Q('.01')*m*n+101*Q('6.08')*b(n)
 # endpoint propagation on n=1..64
 acc=Q(0);rev=Q(0)
 for i in range(1,65):
  D=(G(Q(i))+Q('1.01')*c*acc)/(1-Q('1.01')*c)
  assert D<Q('.02')
  acc+=D
  if i>48:rev+=D
 excess=64*d+c*(rev+48*D)
 B=Q('6.08')*b(Q(64))
 out=D+excess+Q('.01')*(64*m+excess)+101*B+D/40+40*B+Q('.001559')+gap(Q(64))
 print(s,'delta D excess gap KL',*[float(x.b) for x in (d,D,excess,gap(Q(64)),out)],flush=True)
 return out
if __name__=='__main__':
 for s in (90,110,130):
  ans=calc(s,delta(s,4))
  if s==90: assert ans<Q('.014')


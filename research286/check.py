from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=(root/'research178/cert.py').read_text().split("if __name__")[0].replace("research136","research214")
exec(src[:src.index(" t=iv.exp(-s/2)")]+ " a=s\n"+src[src.index(" k=a-R(B)"):])
def certify(delta,w,a,d,c,P,Q):
 w,a,d,c=map(R,(w,a,d,c))
 def H(x):
  return x-1+iv.exp(-x) if x>0 else R(0)
 assert (iv.exp(R('.5'))+1)/(iv.exp(R('.5'))-1)<c
 assert c*(1-iv.exp(-R(4)))>1+w*a+(1-w)*d
 for i in range(500,4001):
  y=R(i)/500
  assert w*H(y-a)+(1-w)*H(y-d)-y*(1-iv.exp(-y))+c*(1-iv.exp(-y/2))**2>R('.000003')
 print('KL',c*R(delta)+w*bound('0',a,'0',*P,n=8192)+(1-w)*bound('0',d,'0',*Q,n=8192),flush=True)
certify('.00055590','.59','2.111','3.99','4.4353',(305,'.08986',300),(415,'.15293',460))
certify('.00185556','.504','1.762','3.487','4.3012',(290,'.07339',290),(395,'.10855',403))

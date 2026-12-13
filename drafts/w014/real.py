exec(open('geom.py').read().split('for a in')[0])
def test(a):
 w=2*a*(1+t)-a*a
 blocks={}
 for d in {tuple(sorted(abs(l))) for l in (K[:,None]+K).reshape(-1,3)}:
  p=K[np.isin((np.square(d-K)).sum(1),t)]
  u=d-p
  T=np.square(u).sum(1);W=2*a*(1+np.square(p).sum(1))-a*a
  v=(p*u).sum(1)/np.sqrt(W*T)
  M=np.outer(v,v)*(np.dot(d,d)<=81)
  m=p@u.T
  R=m*m.T*((np.square(p[:,None]-u).sum(2))<=81)/np.outer(np.sqrt(W*T),np.sqrt(W*T))
  blocks[d]=M,R
 for s in [1.05,1.10,1.15,1.2,1.25,1.3,1.4]:
  print(a,s,sorted([(round(float(np.linalg.eigvalsh((1-s)*M+s*R)[-1]),4),''.join(str(int(q//3)) for q in d)) for d,(M,R) in blocks.items()])[-4:])
for a in [12,15]:test(a)

from fast import *
for i in range(8):
 p=np.load(root/'research027'/('movie%d.npz'%i))
 a=np.arange(7)
 for u in ['S','T']:
  for s in [-1,1]:
   z=p['L']+s*p[u]
   z[:,0,0]=0
   assert not z[:,1:,2:].any()
   b=abs(z)*12.01**(a[:,None]+a)
   assert b.sum((1,2)).max()<2e5 and (b*(a*(a-1))[:,None]).sum((1,2)).max()<800*144 and (b*(a*(a-1))).sum((1,2)).max()<550*144
   print(i,u,b.sum((1,2)).max(),(b*(a*(a-1))[:,None]).sum((1,2)).max()/144,(b*(a*(a-1))).sum((1,2)).max()/144)
 assert (p['V']>=0).all()
 a=np.arange(7)
 H=abs(p['H'][0])*12.01**a
 assert H.sum()<1e5 and H@(a*(a-1))<150*144
 assert (b.sum((1,2))<2e5).all()


from base import *
for i in range(8):
 z=load(i)
 take=np.load(root/'research027'/('movie%d.npz'%i))['take']
 assert min(z['V'].ravel())>=0
 assert take.any()
 worst=F(0)
 for j in range(112):
  h=z['H'][j]
  assert h[4]>F('.041') and abs(h[3])<F('1e-10') and h[2]>0 and abs(h[1])<2 and not h[5:].any()
  if not take[j] and j<111:assert np.array_equal(h[1:],z['H'][j+1,1:])
  for name in ['S','T']:
   p=z[name][j]
   v=[sum(abs(p[x,d-x]) for x in range(d+1)) for d in range(4)]
   assert not any(p[x,y] for x,y in np.ndindex(7,7) if x+y>3)
   assert all(x<=y for x,y in zip(v,[1,5,F('.002'),F('.0005')])),v
  for rev in range(1+int(take[j])):
   b,c=coeff(z,j,rev)
   assert abs(b[0])<1 and abs(b[1])<500 and abs(b[2])<F('1e-10') and abs(b[3]+F(1,12))<F('1e-10')
   if not take[j]:
    assert z['L'][j,0,2]==-250 and not z['L'][j,:,3:].any()
    p=z['S'][j]
    assert not p[:,2:].any() and not p[1:,1].any()
   for s in ([0] if take[j] else [0,-1,1]):
    a=c.copy()
    if s:a+=s*(p[:,0]+2*b*p[0,1]/1000);a[0]+=p[0,1]**2/1000
    assert abs(a[0])<2 and abs(a[1])<1 and a[2]<F('.1') and abs(a[3])<F('.001') and a[4]<F('-.0001')
    assert max(abs(a[5:]))<F('1e-18')
    # max of linear+quadratic+cubic minus quartic, absolute integer bins
    t=max(abs(a[0])+abs(a[1])*r+max(a[2],0)*r*r+abs(a[3])*r**3+a[4]*(r-1)**4 for r in range(1,61))
    worst=max(t,worst)
 print(i,float(worst))

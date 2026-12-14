from pathlib import Path
here=Path(__file__).resolve().parent
src=(here.parent/'research108/run.py').read_text()
src=src[:src.index('  def project')]+'''
  freqv=freq[mask]
  varv=np.array([v[[10,19,46].index(q)] for q in freqv])
  sc=np.sqrt(2*d*freqv);sn=np.sqrt(2*d/varv)
  A=np.zeros((6,5,70))
  coeff=np.zeros((6,70))
  coeff[:,0]=1/sc
  frames=[48,52,56,60,64]
  for j in range(64):
   if take[j]:
    coeff*=(1-d*freqv)[:,None]
    coeff[:,j+1]=1
   if j+1 in frames:
    z=frames.index(j+1)
    A[:,z]=coeff
    A[:,z,65+z]=1/sn
  P=A.transpose(0,2,1)@np.linalg.solve(A@A.transpose(0,2,1),A)
  assert np.max(abs(P@P-P))<1e-12
  def project(a):
   return np.einsum('vij,jbv->ibv',P,a)
  def lift(y):
   a=np.zeros((len(y),)+mask.shape,dtype=complex)
   a[:,mask]=y
   return a
  noise=np.zeros((5,)+mask.shape,dtype=complex)
  actual=base['y'][4*group+i,::(1-2*k)]
  for z,j in enumerate(frames):
   for h in range(3):
    noise[z,1,h,0]=actual[z,h]-xs[j][0,1,h,0]
    noise[z,-1,-h,0]=noise[z,1,h,0].conjugate()
  assert np.max(abs(noise[:,1,[0,1,2],0]-(base['y']-base['films'])[4*group+i,::(1-2*k)]))<1e-10
  full=np.concatenate([(start[i][mask]*sc)[None,None],r[:,:,mask],noise[:,None,mask]*sn])
  center=project(full)
  def pilot(sign):
   x=np.repeat((1-mask)*start[i:i+1]+lift(center[0]/sc),4,axis=0)
   pred=np.zeros((70,4,6),complex)
   for j in range(64):
    b,F,H=mix_front(x)
    mu=x+d*b+d*g*sign*F
    pred[j+1]=(mu-D*x)[:,mask]
    if take[j]:x=mask*D*x+lift(center[j+1])+(1-mask)*mu+e[j]
   return pred
  delta=pilot(sb)-pilot(sa)
  fullnew=full+delta-project(delta)
  assert np.max(abs(project(fullnew)-center))<1e-11
  x=(1-mask)*start[i:i+1]+lift(fullnew[0]/sc)
  shift=np.array([lift(u) for u in (fullnew-full)[1:65]])
  hsum=np.zeros(4)
  cost=mix_front(start[i:i+1])[2]-mix_front(x)[2]+(np.sum(abs(full[65:])**2,axis=(0,2))-np.sum(abs(fullnew[65:])**2,axis=(0,2)))/(4*d)
'''+src[src.index('  for j in range(64):\n   b,F,H=mix_front(x)\n   mu=x+d*b+d*g*sb'):]
src=src.replace('if j+1 in (48,52,56,60,64):assert np.max(abs(mask*(x-xs[j+1])))<1e-11','if j+1 in frames:assert np.max(abs((x-xs[j+1])[:,mask]+(fullnew-full)[65+frames.index(j+1)]/sn))<1e-11')
exec(src)

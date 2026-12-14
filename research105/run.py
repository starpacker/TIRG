from pathlib import Path
here=Path(__file__).resolve().parent
src=(here.parent/'research102/run.py').read_text()
src=src[:src.index('  s=sum')]+'''
  n=8
  j0=2*n
  pts=np.arange(-j0,j0+1)
  X=np.repeat(X,len(pts),axis=0)
  R=np.zeros(len(pts))
  v=np.zeros(len(pts))
  L=M=0
  for a,t in saved:
   b,F,H=mix_front(X)
   r=np.repeat(a[i:i+1],len(pts),axis=0)
   f=np.where(mask,0,F)
   h=d*g*np.sqrt(dot(f,f))
   cumsum=np.r_[0.,np.cumsum(h[1:]+h[:-1])]
   r[:,0,0,0]+=cumsum-cumsum[j0]
   coord=r[:,0,0,0].real/std
   v+=coord/8
   R-=coord**2/2
   y=np.where(mask,r,X+d*b+house(F,r))
'''+src[src.index('   e=y-X-d*b'):]
src=src.replace('scores.append(np.stack([points,R,L,M,np.full(len(R),s)],1))','''assert np.all(np.diff(v)>0)
  lower=max(0,np.searchsorted(v,0)-n)
  keep=np.arange(lower,lower+2*n)
  if not v[n]<0<=v[3*n]:
   keep=np.array([j0])
  assert j0 in keep
  scores.append(np.stack([v,R,L,M,np.full(len(R),v[j0])],1)[keep])''')
exec(src)

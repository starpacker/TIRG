from pathlib import Path
here=Path(__file__).resolve().parent
src=(here.parent/'research102/run.py').read_text()
src=src.replace('here.parent/\'research100','here.parent/\'research100')
src=src.replace(' scores=[]','''
 # auxiliary replay independent of all 64 hidden scalar innovations
 xp=start.copy()
 weights=[]
 for a,t in saved:
  b,F,H=mix_front(xp)
  fh=np.where(mask,0,F)
  weights.append(np.sqrt(dot(fh,fh)))
  r=a.copy()
  r[:,0,0,0]=0
  yp=np.where(mask,a,xp+d*b+house(F,r))
  xp=np.where(t[:,None,None,None],yp,xp)
 weights=np.array(weights)
 norm=np.linalg.norm(weights,axis=0)
 weights[:,norm==0]=1
 weights/=np.linalg.norm(weights,axis=0)
 assert np.max(abs(np.sum(weights**2,axis=0)-1))<1e-12
 scores=[]''')
src=src.replace('sum(r[i,0,0,0].real for r,t in saved)/(8*std)','sum(weights[j,i]*r[i,0,0,0].real for j,(r,t) in enumerate(saved))/std')
src=src.replace('for a,t in saved:\n   b,F,H=mix_front(X)','for j,(a,t) in enumerate(saved):\n   b,F,H=mix_front(X)').replace('(points-s)*std/8','(points-s)*std*weights[j,i]')
assert 'for j,(a,t)' in src
exec(src)

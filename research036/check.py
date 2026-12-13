from pathlib import Path
import numpy as np
src=Path(__file__).with_name('wick.py').read_text().rsplit('exec(source)',1)[0]
exec(src)
# Direct spatial convolution using displacements, only one input.
test="""
def direct(c,l):
 a=[x[0] for x in c]
 b=[x[0] for x in l]
 def corr(x,y,K):
  return sum(K[t]*np.mean(x*np.roll(y,t,axis=(0,1,2))) for t in np.ndindex(K.shape))/K.size
 return [corr(a[0],a[0],C)+2*corr(a[0],b[0],D)+corr(b[0],b[0],E),
  2*corr(a[1],a[1],C*C)+4*corr(a[1],b[1],D*C)+corr(b[1],b[1],E*C+D*D),
  6*corr(a[2],a[2],C**3)+12*corr(a[2],b[2],D*C*C)+corr(b[2],b[2],2*E*C*C+4*D*D*C)]
"""
exec(source.replace('def avg',test+'\ndef avg').replace(' parts=variance(c,l)',''' parts=variance(c,l)
 if abs(a[0])>.08:
  directparts=direct(c,l)
  print(n,parts[:,0],directparts)
  assert np.allclose(parts[:,0],directparts,rtol=1e-10,atol=1e-20)
  raise SystemExit
'''))

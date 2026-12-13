from pathlib import Path
import numpy as np
from numpy.polynomial.polynomial import polyval2d
def movie(i):return np.load(Path(__file__).with_name('movie%d.npz'%i))
if __name__=='__main__':
 x,y=np.meshgrid(np.linspace(-3,3,121),np.linspace(-3,3,121))
 for i in range(8):
  z=movie(i)
  a=np.array([polyval2d(x,y,c) for c in z['A']])
  def count(d):
   mask=np.abs(x-y)<d
   return ((np.min(a[:,mask],axis=1)<0)&(np.max(a[:,mask],axis=1)>0))
  print(i,'crossing',*[sum(count(t)) for t in [.001,.1,.3,7]],'rejected',sum(~z['take']),'rejection crosses near',sum(~z['take']&count(.3)),'rejection minima of -a',np.round((-a[~z['take']][:,abs(x-y)<.3]).min(1),5),'max near',np.max(abs(a[:,abs(x-y)<.3])))

from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'research133'))
from sdp import *
if __name__=='__main__':
 for l in [.35,.45,.55]:
  X,var=solve(1,l,16,.37,120)
  jump,off=layout()
  full=build(1,l)[0]
  skew=np.concatenate([(X[i:j].reshape(M.shape)*np.sqrt(np.outer((32*(a+1)-256)*b,(32*(a+1)-256)*b))-M).ravel() for (M,R,a,b),i,j in zip(full,off,off[1:])])
  Z=np.rint(skew*4096).astype('int64')
  print(l,var,abs(Z+Z[jump]).max())
  np.savez_compressed(here/f'skew{round(l*100)}.npz',Z=Z)

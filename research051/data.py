from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
exec((root/'research047/run.py').read_text().split('data=[]')[0])
fields=[]
for i,j,x in rows:
 X=np.zeros((N,N,7),complex)
 X[I[:,None],I]=x[idx[:,None],idx,:7]
 fields.append(X*mask)
np.save(here/'dev.npy',fields)

from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
src=(here.parent/'research134/layout.py').read_text().split("if __name__")[0]
exec(src.replace('if dot(x,x)<=9','if 0<dot(x,x)<=9').replace('r=dot(d,d)','r=int(x==u)*dot(x,x)*dot(y,y)*4//(1+int(x!=y))'))
if __name__=='__main__':
 data,dims=layout()
 np.savez(here/'index.npz',data=data,dims=dims)


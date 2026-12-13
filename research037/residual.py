from pathlib import Path
old=Path(__file__).resolve().parents[1]/'research036'
src=(old/'wick.py').read_text().rsplit('exec(source)',1)[0]
exec(src)
code="""
from math import comb
def residual(y,B):
 sd=np.sqrt(.246)
 dp=B*(y+B/2)
 r=[sd*(y*y+.246+dp),.246*(y+B/2),np.full_like(y,sd**3/3)]
 p=[sd*dp,np.broadcast_to(.123*B,y.shape)]
 means=0
 terms=[0]*6
 for i,u in enumerate(r,1):
  for j,v in enumerate(p,1):
   norm=(avg(u**4)*avg(v**4))**.25/np.sqrt(123)
   for k in range(min(i,j)+1):
    l=i+j-2*k
    scale=comb(i,k)*comb(j,k)*factorial(k)
    if l==0:
     means+=scale*avg(u*irfftn(ft(v)*conv(123*C**(k+1)),axes=axes,s=y.shape[-3:],norm='forward'))
    else:terms[l]+=scale*np.sqrt(factorial(l))*norm
 return d/4*means,d/4*np.array(terms[1:])
"""
source=source.replace('def avg',code+'\ndef avg')
source=source.replace(' non=d/4*(r4*p4)**.25',''' mu,bounds=residual(y,B)
 mean-=mu
 non=np.sqrt(np.sum(bounds**2,axis=0))''').replace(' rms=np.sqrt((offset+mean)**2+var)+non',''' bounds[:3]+=np.sqrt(np.maximum(parts,0))
 rms=np.sqrt((offset+mean)**2+np.sum(bounds**2,axis=0))''').replace("'wick.csv'","'residual.csv'")
exec(source)

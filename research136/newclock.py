from pathlib import Path
import sys
here=Path(__file__).resolve().parent
old=here.parent/'research132'
sys.path.insert(0,str(old))
from radial import *
src=(old/'cone.py').read_text().split('def cone():')[1].split('if __name__')[0]
src=src.replace('here/','old/').replace('R(rad)*(i-i0)/700','R(rad)*dist(R(i)/100,R(i0)/100)')
def dist(t,t0):
 # T <= sqrt(11) * 81/82 < 3.28
 if t>=R('3.28'):return R(100)
 a=R(11)*R(81)**2/82**2
 h=(t*iv.sqrt(a-t0*t0)-t0*iv.sqrt(a-t*t))/a
 return h /iv.sqrt(2*(1+iv.sqrt(1-h*h)))
# sin(delta/2) = sin(delta)/sqrt(2*(1+cos(delta)))
src=src.replace('p=min(p,up(z)/den)','p=R(0) if i>=328 else min(p,up(z)/den)')
exec('def tight():'+src)
import radial
radial.data=tight()
src=(old/'clock.py').read_text().replace('here/','Path(__file__).parent/')
exec(src)


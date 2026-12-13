from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research022'))
import check
from fractions import Fraction as F
import hazard
import population
from mpmath import iv
m=F('.001771');v=F('.0000002413')
hazard.m=population.m=m
hazard.v=population.v=v
old=check.load
def modified(name,key,value):
 code=(check.base/(name+'.py')).read_text()
 assert code.count(key)==1
 code=code.replace(key,value).replace('.001883','.001771').replace('.0000002574','.0000002413')
 code=code.replace('.070385','.06191').replace('.081545','.07121')
 ns={'__name__':name}
 exec(code,ns)
 return ns
check.load=modified
a=modified('alternate10','C=(j+1)*(2*m*b+I.sqrt(v*u))/2','C=(u+4*b*b)/24+(b*b+(j+1)**2*v)/2')
delta=a['delta'](20000)
assert delta<a['Q']('.00003104')
hazard.delta0=F('.00003104')
u=check.barrier()
f=modified('finite10',check.C,'C=Y/24+n*n*(m*m+v)/2')
assert f['m']==m and f['v']==v
for k in [1,0]:f['calc'](u,k)
a['check'](delta)

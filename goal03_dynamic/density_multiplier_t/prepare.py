"""Residual center and norm bound from Wick contractions."""
from size import *
import sys
from math import ceil
from sweep import costs,modes
def up(x):
    n=ceil(x*10**24)
    return str(n//10**24)+'.'+str(n%10**24).zfill(24)
def prepare():
    a,counts=raw()
    total=sum(a[1,j]for j in counts)
    g2=F(read('hodge_force/checked')['i_(D-U) H']['total_energy_upper'])
    sigma=F(read('density_high/summary')['bands']['144']['sigma'])
    tau=root(g2+sigma*root(total))
    assert tau<F('.10636')
    mom={str(k):{str(j):up(v)for j,v in costs(k).items()}for k in modes}
    return dict(variance=up(total),tau=up(tau),degree={d:up(a[1,d])for d in counts},moments=mom)
def record(name,data):
    path=here/(name+'.json')
    if '--write' in sys.argv:
        with path.open('x',encoding='ascii')as f:
            json.dump(data,f,indent=1);f.write('\n')
    elif path.is_file():assert json.loads(path.read_bytes())==json.loads(json.dumps(data))
if __name__=='__main__':
    d=prepare()
    record('inputs',d)
    print(json.dumps(d,indent=1))

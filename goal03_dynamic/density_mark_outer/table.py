"""Static convolution norms and exact phase bins for the outer derivative."""
from pathlib import Path
from collections import Counter,defaultdict
from math import comb, factorial, prod, sqrt
from functools import cache
import sys, subprocess, os, tempfile, json
import numpy as np
here=Path(__file__).resolve().parent
def system(name='kernel',work=None):
    if work is None:work=Path(tempfile.mkdtemp(prefix='tirg_outer_'))
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
    exe=work/(name+('.exe' if os.name=='nt'else ''))
    subprocess.run([*cc,'-O3',str(here/(name+'.c')),'-o',str(exe)],cwd=work,check=True)
    return exe

def xyz(key):
    z=(key+16)%32-16
    val=(key-z)//32
    y=(val+16)%32-16
    return (val-y)//32,y,z

def readkernel(exe,K,limit=9):
    co=defaultdict(dict);detail={}
    for line in subprocess.check_output([str(exe),str(K),str(limit)]).splitlines():
        op,n,l,u,v=line.split()
        n,l=int(n),int(l)
        if op==b'k':
            detail[n]=(l,float(u),float(v))
        else:co[n,l][xyz(int(u))]=float(v)
    for (n,l),b in co.items():assert abs(factorial(n)*sum(b.values())-detail[n][-1])<1.e-10
    return co,detail

def setcost(co,k,pmax=24):
    # Same frontier bound as density_multiplier_t/sweep.py for degrees 1..5.
    @cache
    def norm(n,l,j,z):
        r=(3*z)**2
        a=max((v for key,v in co[n,l].items() if sum((u+j*w)**2 for u,w in zip(key,k))<=r),default=0.)
        return sqrt(a)
    powers={}
    for p in range(2,pmax+1,2):
        x=Counter({0:1.})
        for t in range(p):
            j=t if 2*t<p else t-p
            y=Counter()
            for b,c in x.items():
                for n in range(1,6):
                    for l in range(1+min(n,b)):
                        m=n+b-2*l
                        if m<=5*(p-1-t):
                            y[m]+=c*comb(n,l)*comb(b,l)*factorial(l)*norm(n,l,j,b-l)
            x=y
        powers[p]=x[0]**(1/p)
    return powers
def omega(k):
    # Omega has entries .36(|j|^2-|k|^2)Y_{k-j}; fold conjugate pairs.
    import itertools
    z=Counter()
    for j in itertools.product(range(-3,4),repeat=3):
        b=tuple(i-t for i,t in zip(k,j))
        u=sum(x*x for x in j);v=sum(x*x for x in b)
        if max(u,v)>9 or v==0:continue
        z[min(b,tuple(-x for x in b))]+=(.36*(u-sum(x*x for x in k)))**2/(2.974+9*v)
    a=[1.]+[0.]*12
    for x in z.values():
        for n in range(1,13):a[n]+=x*a[n-1]
    return {2*n:(factorial(n)*a[n])**(.5/n)for n in range(1,13)}
def main(exe):
    z={}
    for s,k in [('a',(0,0,1)),('d',(0,1,1)),('c',(0,1,2))]:
        co,t=readkernel(exe,sum(x*x for x in k))
        p=setcost(co,k)
        np.testing.assert_allclose(p[2]**2,sum(x[-1]for x in t.values()),rtol=1.e-10)
        z[s]=dict(kernel=t,moments=p,omega=omega(k))
        print(s,t,p,flush=True)
    return z
if __name__=='__main__':
    exe=Path(sys.argv[sys.argv.index('--exe')+1]) if '--exe'in sys.argv else system()
    data=main(exe)
    p=here/'kernel.json'
    if '--write'in sys.argv:
        with p.open('x')as g:json.dump(data,g,indent=1);g.write('\n')
    elif p.exists():
        old=json.loads(p.read_text())
        for s,k in data.items():
            for tag,y in k.items():
                np.testing.assert_allclose(list(y.values()),list(old[s][tag].values()),rtol=1.e-11)

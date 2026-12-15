"""Run from any directory. --full recomputes the auxiliary input file."""
from pathlib import Path
import os,sys,subprocess,hashlib
os.environ['OPENBLAS_NUM_THREADS']='1'
root=Path(__file__).resolve().parent
def check():
    import numpy as np
    from fractions import Fraction as F
    from local import abc,k
    assert abc.shape==(24,3)
    a,b,c=np.array([-115,-195,-920])
    weights=np.array([a,b,c])
    eta=2*weights-weights.sum()
    assert list(eta)==[1000,840,-610]
    # Formal polynomial coefficient of lag 1 in shifted edge
    import sympy as s
    x=s.symbols('x:3')
    drift=s.symbols('d:3')
    h=s.symbols('h')
    y=[x[i]+h*drift[i] for i in range(3)]
    W=Z=0
    for i in range(3):
        j,l=(i+1)%3,(i+2)%3
        W+=int(weights[i])*(x[j]*x[l]*y[i]-x[i]*y[j]*y[l])
        Z+=int(eta[i])*x[j]*x[l]*drift[i]
    assert (W.diff(h).subs(h,0)-Z).expand()==0
    for x,y in [('1.9749386673e-5','.000397'),('2.685e-9','5.43e-8'),('1.262e-8','2.56e-7')]:
        assert F('20.1')*F(x)<F(y)
    print('edge identity and auxiliary prices checked',flush=True)
if __name__=='__main__':
    check()
    for item in ['fast.py','wick.py --point','clock.py','gibbs.py'+(' --redo' if '--full' in sys.argv else ''),'cert.py']:
        subprocess.run([sys.executable,'-X','utf8','-B',*item.split()],cwd=root,check=True)
    print('gibbs.npy',hashlib.sha256((root/'gibbs.npy').read_bytes()).hexdigest())

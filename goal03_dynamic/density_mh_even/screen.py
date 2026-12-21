"""Quick floating feasibility screen for the even exposure tail."""
from pathlib import Path
import sys
base=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(base/'goal03r4_next/memory_response'))
from contrast import knots
import numpy as np,math
arr=[None,None,[.999746,.029695],None,[1.000405,.031641,.002916],None,[1.003476,.034375,.003699,.000859]]
def screen():
    x,w=np.polynomial.hermite.hermgauss(72)
    x*=math.sqrt(2)
    w/=math.sqrt(math.pi)
    q=[(float(u)/2,float(p)) for u,p in knots()if u<=.55]
    for i in range(1,60):
        q.append((i/1000,1))
    q=sorted(q)
    for a,b in [(1,0),(1,2),(3,2),(5,4),(7,6),(9,8)]:
        result=0
        prev=0
        adds=0
        m2=0
        for (r,p),(t,_)in zip(q,q[1:]):
            z=x*math.sqrt(t)
            M=np.exp(-t/2)*np.cosh(z)
            N=np.exp(-t/2)*np.sinh(z)
            lead=1
            y=z
            for j in range(2,b+1):
                lead,y=y,z*y-t*(j-1)*lead
                M-=y/math.factorial(j) if j%2==0 else 0
                N-=y/math.factorial(j) if j%2 else 0
            if a>1:N-=(z*y-t*b*lead)/math.factorial(a)
            N-=z
            M-=1
            def mm(k):
                return sum(math.comb(k,2*j)*v*(w@(N**(k-2*j)*M**(2*j)))for j,v in enumerate(arr[k]))
            cost,k=min((mm(d)**(2/d)*p**(1-2/d),d)for d in [2,4,6])
            slope=(1-2/k)*cost/p
            if slope<prev:adds+=1
            prev=slope
            m2+=mm(2)*(t-r)
            result+=cost*(t-r)
        print(a,b,math.sqrt(result),math.sqrt(m2),adds,flush=True)
if __name__=='__main__':screen()

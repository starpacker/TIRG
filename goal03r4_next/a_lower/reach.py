from pathlib import Path
import sys,numpy as np
here=Path(__file__).resolve().parent
r3=here.parents[1]/'goal03r3'
sys.path.insert(0,str(r3/'pupil'))
import tailprice as L
from scipy.special import ndtr
def run():
    top,idx,t,scale=L.checked(512)
    p=np.array([float(L.order(512*16384,r)) for r in L.ranks])
    v=L.tube.guess(p[:,None],t[None,1:],t[None,1:]/scale[None,1:],0,0,False)
    pp=np.column_stack((p,ndtr(v)))
    for j in range(3):
        for b in [1,2,4,8,12,32,64,128]:
            x=np.broadcast_to(top[-b],top.shape) if b>1 else top
            cost,trace=L.integrate(L.schedule(x,pp,j),j,L.caps[2*j])
            print('best',j,b,float(cost))
            if b==1:
                for (rank,k),z,p,d in sorted(trace,key=lambda z:-z[-1])[:9]:
                    print(rank,k,round(t[k],3),round(scale[k],3),round(float(z),2),float(p),round(float(d),5))
if __name__=='__main__':run()

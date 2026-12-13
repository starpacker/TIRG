from pathlib import Path
import runpy,numpy as np
here=Path(__file__).resolve().parent
def capture():
 z=runpy.run_path(str(here.parent/'research024/transfer.py'))
 for k,path in enumerate(z['ctx']['paths']):
  data=z['collect'](path)
  for i in range(4):
   A=[];L=[];S=[];T=[];H=[];take=[]
   for start,end,f,r,flag in data:
    # coordinates: absolute starting mean z, increment v=(new-old)
    from numpy.polynomial import Polynomial as P
    def edge(c,x,y):
     C,Z,U,b,w,h=[a[i] for a in c]
     X=P([-x,1]);Y=P([-y,1])
     q=np.zeros((7,7));s=q.copy();p=q.copy()
     for mat,poly in [(q,P(C)(X)),(s,P(U)(X)-w),(p,P(h)(X))]:
      mat[:len(poly.coef),0]+=poly.coef
     q[0,:3]+=(Y*Y).coef
     a=P(Z)(X).coef
     q[:len(a),:2]+=2*np.outer(a,Y.coef)
     s[0,:2]+=b*Y.coef
     return -q/.004,s+w*np.eye(7)[0,:,None]*np.eye(7)[0,None,:],w,p
    l,s,w,h=edge(f,start[i],end[i]);m,t,u,g=edge(r,end[i],start[i])
    A.append(h-g.T+m.T-l);L.append(l);S.append(s);T.append(t.T);H.append(h[:,0]);take.append(flag[i])
    assert max(abs(start[i]),abs(end[i]))<3
   np.savez(here/('movie%d.npz'%(4*k+i)),A=A,L=L,S=S,T=T,H=H,take=take,V=np.array([[x[2][4][i],x[3][4][i]] for x in data]))
if __name__=='__main__':capture()

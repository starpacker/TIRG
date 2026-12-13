from pathlib import Path
from fractions import Fraction as Q
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research023'))
import static as st
def energy(r):
 code=st.src('tensor_bound')
 code=code.replace('V=[1-c/int(x) for x in q]','V=new')
 code=code.replace('B=9*K@K.T','B=9*K@K.T+r')
 code=code.replace('H=sum((4*M*Q(int(x-1),int(x))+8*y)**2','H=sum((2*Q(abs(int(x-1-r)),int(x))+8*y)**2')
 code=code.replace('mu=(M*M+2*sum(T))','mu=(Q(1,4)+2*sum(T))')
 code=code.replace('return mu,var,z0','return mu,var,z0')
 ns=dict(__name__='trace',r=r,new=list(st.V.values()))
 exec(code,ns)
 return ns['energy']()
if __name__=='__main__':
 m=sum((st.q[i]-1)/(st.q[i]+Q('3.37')/2) for i in st.K)
 M=sum(Q(st.q[i]-1,st.q[i])*st.V[i] for i in st.K)
 w=sum(st.V[i]/st.q[i] for i in st.K)
 assert Q('3.33')<sum(1/(q+w/2) for q in st.q.values())<w<Q('3.37')
 assert 114<m<M<Q('114.24')
 print('mean bracket',float(m),float(M))
 for r in (0,4):
  a,b,c=energy(r)
  print('endpoint',r,float(a),float(b),float(c))
  assert a<Q('.000466') and b<Q('3.8e-8')

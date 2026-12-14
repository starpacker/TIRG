import numpy as np
from scipy.optimize import minimize
from pathlib import Path
root=Path(__file__).resolve().parents[1]
def grid(v,d4,d6,L=5400,M=375):
 src=(root/'research160/control.py').read_text().split(' # upper Riemann')[0].replace('5700',str(L)).replace('410',str(M)).replace('7101',str(d4)).replace('84678500',str(d6)).replace('s(6)','s(4.694)').replace("R('1.62')*s(11)","R('1.62')*s(4.694)")
 ns={}
 exec(src+' return B,E,F,J,d',ns)
 B,E,F,J,d=ns['run'](.011,0,1)
 n=40
 def f(y):
  h=.016/n*(np.cumsum(y)-y*.5)*d
  e=E*h+2*F*h**2+4*J*h**3
  c=np.sqrt(1/3+2/3*(1-y)**2+2*np.sqrt(2)/3*B*h+2/3*(B*h)**2)
  return np.mean((c+e/np.sqrt(v))**2)
 z=minimize(f,np.linspace(0,1,n),bounds=[(0,1)]*n)
 print(z.fun,z.x.round(3))
grid(.4355,2091,28714556)
grid(1.63044,7101,84678500)

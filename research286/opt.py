from pathlib import Path
s=(Path(__file__).resolve().parents[1]/'research178/opt.py').read_text().split('for delta in')[0]
s=s.replace('research136','research214').replace('a,b,h=z','a,b,h,A=z').replace('-(s-a-','-A*(s-a-').replace('C*delta+(1+h)*front.min()+back.min()','C*delta+A*((1+h)*front.min()+back.min())').replace('print(a,b','print(A,a,b')
exec(s)
for delta in [.00185,.00055590]:
 for cap in [1,5]:
  z=differential_evolution(obj,[(1,2.6),(.29,.37),(.04,1),(1,cap)],args=(delta,),seed=286,tol=1e-6)
  obj(z.x,delta,True)

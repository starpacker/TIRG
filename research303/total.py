from pathlib import Path
root=Path(__file__).resolve().parents[1]
source=(root/'research302/total.py').read_text().replace("np.save(root/'research302/total.npy'","np.save(root/'research303/total.npy'")
exec(source.replace('assert np.all(v[3:]>0)',"""
u0,u1=np.sqrt(load('research303/f.npy').T)
o2=1.779*np.sqrt(2e-7)
v[3]+=np.sqrt(3)*(u1*o2-b*f2)
v[4]+=np.sqrt(6)/2*f2*(o2-f2)
one+=u0*u1-b*b/2+np.sqrt(2)*f2*(u1-b)
assert np.all(v[3:]>0)
"""))
np.save(root/'research303/summary.npy',[q,base,high*A,gate])

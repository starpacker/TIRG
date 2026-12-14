from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research245/run.py').read_text().split('def make')[0])
out=root/'research251'
rows=[]
for k,(X,Z,U,film,S) in enumerate(paths):
 states,prop,flags=get(X,Z,U)
 for i in range(4):
  a=states[[0,48,64,112],i,3,0,0]
  z=2*abs(a)**2
  u=z[1]+z[2]-z[0]-z[3]
  h=2*(a[1]+a[2]-a[0]-a[3]).real
  assert np.isclose(u,2*np.real((a[1]-a[0])*(a[1]+a[0]).conj()+(a[2]-a[3])*(a[2]+a[3]).conj()))
  for s in (1,-1):
   for q in (1,1j,-1,-1j):
    c=a[::s]*q
    assert np.isclose(u,2*abs(c)**2@np.array([-1,1,1,-1]))
  rows.append([4*k+i,*z,h,u,np.sign(h),np.sign(u)])
np.savetxt(out/'energies.txt',rows)
print(np.array(rows)[:,[0,5,6,7,8]])

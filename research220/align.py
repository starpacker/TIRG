from pathlib import Path
src=Path(__file__).with_name('shear.py').read_text().split('exec(s)')[0]
exec(src)
s=s.replace('records=[]',"""
def align(x,e):
 u=(freq-1)**2*x
 norm=np.sqrt(dot(u,u))
 u=u/np.where(norm,norm,1)[:,None,None,None]
 u[:,0,0,0]-=(norm>0)
 return e-dot(u,e)[:,None,None,None]*u
records=[]""").replace('    sub=calc(new,z[::step]',"""    zz=z.copy()
    if (~t).any():
     zz[~t]=align(new[::step][:-1][~t],align(x[:-1][~t],z[~t]))
     assert abs(dot(zz,zz)-dot(z,z)).max()<1e-12
    sub=calc(new,zz[::step]""").replace("here/'shear.txt'","here/'aligned.txt'")
exec(s)

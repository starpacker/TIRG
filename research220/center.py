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
s=s.replace("  mat=[]","""  q0=np.array([10,19,46])
  a0=2/q0/anchor['var']
  den=2+d*q0*(len(uniq)-2)
  c[ix]=(c[ix]*den+a0*w[(slice(48,65,4),*ix)].sum(0))/(den+5*a0)
  c[-1,[0,-1,-2],0]=c[ix].conj()
  mat=[]""").replace("here/'aligned.txt'","here/'center.txt'")
exec(s)

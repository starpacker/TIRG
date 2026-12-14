from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=(root/'research324/coeff.py').read_text()
extra="""
  sel=np.where(~mv)[0]
  if len(sel):
   vec=norm(v)[sel]
   t=dot(vec,r[sel])/np.sqrt(2*d)
   w=ndtri((ndtr(t)[:,None]+np.arange(count)/count)%1)
   des=dest[sel,None]+vec[:,None]*((w-t[:,None])*np.sqrt(2*d))[:,:,None,None,None]
   b0=np.repeat(a0[sel],count,axis=0)
   b1=des.reshape(b0.shape)
   l,p,cost,H=conv(b0,b1)
   tt,q,back,J=conv(b1,b0)
   accept=H-tr(J)+tr(tt)-l
   l[:,0,0]+=(w.ravel()**2-np.repeat(t*t,count))/2
   fold=lambda y:y.reshape(len(sel),count,*y.shape[1:])
   out.update(Lr=fold(l),Ar=fold(accept),Sr=fold(p),sel=sel)
   assert np.max(abs(out['Lr'][:,0]-out['L'][sel]))<1e-9
"""
src=src.replace('  np.savez_compressed',extra+'  np.savez_compressed').replace('research324/movie','research325/movie')
from scipy.special import ndtr,ndtri
count=16
exec(src)

from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research245/run.py').read_text().split("if __name__=='__main__':")[0])
for k,(X,Z,U,film,S) in enumerate(paths):
 states,prop,flags=get(X,Z,U)
 for i in range(4):
  idx=4*k+i
  st=states[:,i]
  t=flags[:,i]
  b=mix_front(st)[0]
  rev=np.where(t[:,None,None,None],st[:-1]-st[1:]-d*b[1:],prop[:,i])[::-1]
  f=dyn(make(st,prop[:,i],t),t,112)
  r=dyn(make(st[::-1],rev,t[::-1]),t[::-1],112)
  err=np.max(abs(np.array(f[3:])-np.array(r[5:]+r[3:5])))
  print(idx,f[:3],err,flush=True)
  assert err<1e-7
  np.savetxt(here/f'full{idx}.txt',[f,r])

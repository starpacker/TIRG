from pathlib import Path
s=Path('../iter007/grid.py').read_text()
s=s[:s.index('  result=[]')]+'''  for wing in (range(47,-1,-1),range(64,112)):
   m=0;data=[]
   for j0 in wing:
    ok=bool(archive[index,j0,10,1])
    l=path[j0+1 if j0<48 else j0][0]
    r=path[j0 if j0<48 else j0+1][0] if ok else proposals[j0][0]
    def calc(t):
     x0=l.copy();y0=r.copy()
     x0[61]+=t*m/32;y0[61]+=t*(m+1)/32
     _,f,g,h=state(x0);_,b,d,w=state(y0)
     e=y0-x0+dt*g;o=x0-y0+dt*d
     norm=lambda z:-dot(z,z)/(4*dt)
     u,F=(o,b) if ok else (e,f)
     return [norm(e),h-w+norm(o)-norm(e),(norm(u-dt*F/50)-norm(u+dt*F/50))/2]
    data.append([calc(V(jj)/2) for jj in range(-3,4)])
    m+=int(ok)
   stream.write(np.asarray(data,dtype='<f8').tobytes())
  print(json.dumps([index,err.astype(float).tolist()]),file=out,flush=True)
'''+s[s.index('for p in P:record'):]
s=s.replace('from choose import select','').replace('spatial.gz','grid.gz')
Path('grid.py').write_text(s)

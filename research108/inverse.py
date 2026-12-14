from pathlib import Path
here=Path(__file__).resolve().parent
s=(here/'run.py').read_text()
s=s.replace('  for j in range(64):\n   b,F,H=mix_front(x)','  xr=x.copy();err=0.;raw=[]\n  for j in range(64):\n   b,F,H=mix_front(x)')
s=s.replace('   u=y-x-d*b','''   vr=mask*(y-D*x)
   hr=(1-mask)*(y-mu)
   raw.append(vr)
   br,fr,_=mix_front(xr)
   yr=mask*(D*xr+vr-shift[j])+(1-mask)*(xr+d*br+d*g*sa*fr)+hr
   err=max(err,np.max(abs(yr-edges[j][0][i:i+1])),np.max(abs(hr-e[j])))
   if take[j]:xr=yr
   u=y-x-d*b''')
s=s.replace('  out.append','''  err=max(err,np.max(abs(project(np.array(raw))-center)))
  print('roundtrip',err)
  assert err<1e-11
  out.append''')
s=s.replace('exec(\'for group,\'','exec(\'for group,\'').replace("src.split('for group,')[1].split('   u,r,l,m,s=a.T')[0]","src.split('for group,')[1].split('  for i,a in enumerate')[0]+'  assert len(compress(x,edges,ref))==4'")
exec(s)

from pathlib import Path
here=Path(__file__).resolve().parent
exec((here/'run.py').read_text().replace('exec(src)','pass'))
src=src.replace('  hsum=np.zeros(4)','''  raw=[x[:,mask]*sc]
  rec=[]
  xr=np.repeat(start[i:i+1],4,axis=0)
  err=0
  obs=[]
  hsum=np.zeros(4)''')
src=src.replace('   u=y-x-d*b','''   rv=(y-D*x)[:,mask]
   eh=(1-mask)*(y-mu)
   raw.append(rv)
   rec.append(eh)
   br,fr,_=mix_front(xr)
   yr=mask*D*xr+lift(rv-(fullnew-full)[j+1])+(1-mask)*(xr+d*br+d*g*sa*fr)+eh
   err=max(err,np.max(abs(yr-edges[j][0][i:i+1])))
   if take[j]:xr=yr
   u=y-x-d*b''')
src=src.replace('  out.append','''  backfull=np.concatenate([np.array(raw),fullnew[65:]])
  center=project(backfull)
  e=np.array(rec)
  reverse=pilot(sa)-pilot(sb)
  err=max(err,np.max(abs(backfull+reverse-project(reverse)-full)))
  print(err,flush=True)
  assert err<1e-10
  out.append''')
src=src.replace("src.split('for group,')[1].split('   u,r,l,m,s=a.T')[0]","src.split('for group,')[1].split('  for i,a in enumerate')[0]+'  assert len(compress(x,edges,ref))==4'")
exec(src.replace('np.repeat((1-mask)*start[i:i+1]+lift(center[0]/sc),4,axis=0)','np.broadcast_to((1-mask)*start[i:i+1]+lift(center[0]/sc),(4,)+mask.shape)'))

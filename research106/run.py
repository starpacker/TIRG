from pathlib import Path
here=Path(__file__).resolve().parent
src=(here.parent/'research102/run.py').read_text()
src=src[:src.index('  s=sum')]+'''
  sign=np.array([0,1,-1,1,-1])
  X=np.repeat(X,5,axis=0)
  R=np.zeros(5)
  vis=np.zeros(5)
  L=M=0
  for a,t in saved:
   b,F,H=mix_front(X)
   r=np.repeat(a[i:i+1],5,axis=0)
   f=np.where(mask,0,F)
   h=d*g*np.sqrt(dot(f,f))
   r[1:3,0,0,0]-=sign[1:3]*h[1:3]
   r[3:,0,0,0]+=sign[3:]*h[0]
   y=np.where(mask,r,X+d*b+house(F,r))
'''+src[src.index('   e=y-X-d*b'):]
src=src.replace('   M=M+1e-7*dot(F,F)','''   M=M+1e-7*dot(F,F)
   vis+=sign*.01*dot(e,mask*F)-1e-7*dot(mask*F,mask*F)''').replace('L[j0],M[j0]','L[0],M[0]')
src=src.replace('scores.append(np.stack([points,R,L,M,np.full(len(R),s)],1))','scores.append(np.stack([sign,R,L,M,vis],1))')
src=src[:src.index('   u,r,l,m,s=a.T')]+'''
   print(4*group+i,k,a[1:,1]-a[0,1],flush=True)
'''
exec(src)

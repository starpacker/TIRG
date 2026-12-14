from pathlib import Path
home=Path(__file__).resolve().parent
s=(home.parent/'research207/pair.py').read_text()
exec(s.split('def run(both')[0])
def fields(both,n):
 def mat(g):
  a=np.stack([np.loadtxt((d/f'col{i}.txt') if not g else ((home if g>=8 else home.parent/'research208')/f'col{i}_{g}.txt')).reshape(8,2,3)[:,:1+both] for i in k],1)
  r,p,q=a.transpose(3,0,1,2)
  return np.stack([r+p,r+q],axis=-1)
 g=np.concatenate([mat(j) for j in range(n)],axis=2)
 z=logsumexp(g,axis=2)
 X=np.tanh((z[:,:,0]-z[:,:,1])/2)
 L=np.logaddexp(z[:,:,0],z[:,:,1])
 if n==1:assert abs(X-np.loadtxt(d/f'scores{both}.txt')).max()<1e-12
 return X,L
code=s[s.index('def run(both'):s.index('for b0 in')]
code=code[:code.index(' X=np.loadtxt')]+''' X,L=fields(both,n)
'''+code[code.index(' wt=softmax'):]
code=code.replace('  assert abs(r3','  if n==1:assert abs(r3').replace('r4,base,lo,hi','r4,base,lo,hi,b,wt@(x*x),x@wt').replace("f'pair{both}","f'n{n}pair{both}").replace('[:,4:]','[:,4:7]').replace('print(both,adapt,','print(n,both,adapt,')
exec(code)
if __name__=='__main__':
 import sys
 for n in map(int,sys.argv[1:]):
  for bo in (0,1):
   for ad in (0,1):run(bo,ad)

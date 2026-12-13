import numpy as np,subprocess
s=np.fromfile('sites.bin','<f8').reshape(-1,241)
flag=s[:,2]>s[:,1]+1
p=subprocess.run(['./tensors'],input=s[flag].tobytes(),stdout=subprocess.PIPE,check=True)
v=np.fromfile('inclusion.bin','<f8').reshape(-1,75,2)
r=np.frombuffer(p.stdout,'<f8').reshape(-1,75,2)
a=v[flag]
assert ((a+r[:,:,::-1])>=0).all()
print('max gap-positive widths',a.sum(2)[:,1:].max(),r.sum(2)[:,1:].max())
v[flag]=r
v.tofile('values.bin')

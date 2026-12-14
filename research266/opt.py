from measure import *
f=np.load(Path(__file__).with_name('gram.npz'))
s=f['s']
def cost(x):
 v=x/s
 def norm(A):return np.sqrt(np.maximum(0,(A@v)@v))
 return np.array([np.sqrt(np.exp(m*m)-1)*norm(f['stat'])]+[np.exp(m*m/2)*a*f['h']@norm(f[b]) for a,b in [(.471,'D'),(.837,'E')]])
def fun(x):return cost(x).sum()
sol=minimize(fun,np.ones(3)/3,constraints={'type':'eq','fun':lambda x:x.sum()-1},tol=1e-12)
for x in [*np.eye(3),sol.x]:print(x,cost(x),fun(x),x/s*s[0])
print(sol.success)

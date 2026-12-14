from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=(root/'research327/haar.py').read_text()
src=src.replace('def evals(x,y):',"""
pairs=[(int(c),key(a,b,61)) for a,b,c in zip(i,j,k)]
labels={p:l for l,p in enumerate(sorted(set(pairs)))}
ix2=np.array([labels[p] for p in pairs])
assert all((t==())==(not z) for t,z in zip(keys,nz))
def evals(x,y):""")
src=src.replace(' return [L.sum()',""" f=np.zeros((len(x),len(labels)),complex)
 np.add.at(f.T,ix2,(X[:,i]*X[:,j]*(C/.01)).T)
 cost=1e-7*(abs(f)**2).sum()
 zero=1e-7*(abs(f[:,labels[(61,())]])**2).sum()
 return [cost,zero,L.sum()""")
src=src.replace('data.npy','correct.npy').replace('v,v[:,1]+v[:,2]-v[:,3]','v,v[:,3]+v[:,4]-v[:,0],v[:,4]-v[:,0]+v[:,1]')
exec(src)

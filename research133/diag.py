from pilot import *
for beta,mix in [(0,1),(1,.7),(1,.4)]:
 data,var=build(beta,mix)
 vals=[]
 for d,(M,R,a,b) in zip(sorted(orbits),data):
  w=np.sqrt((30*(a+1)-225)*b)
  vals.append((np.linalg.eigvalsh((1.15*R-.15*M)/np.outer(w,w))[-1],d))
 print(sorted(vals,reverse=True)[:7])

from pathlib import Path
src=Path(__file__).with_name('screen.py').read_text().split("if __name__")[0]
code="""
 # Third and lower raw moments for mean bounds
 v1=r
 vsec=r*r+h
 vthird=r**3+3*r*h
 mean=avg(2*B*((r+delta)**3+3*h*(r+delta))+2*x*(3*delta*vsec+3*delta**2*r+delta**3)+3*delta*vthird+3*delta**2*vsec+delta**3*r)
 der=norm(6*B*(v2+2*delta*v+delta**2)+2*x*(6*delta*v+3*delta**2)+9*delta*v2+6*delta**2*v+delta**3)
 trap=(mean+cp.sqrt(.002)*der)/24
 change0=delta*(1+(x+B)**2/2)+B*((x+B/2)*r+(r*r+h)/2)
 D=B*(y+B/2)
 mean=avg(R*P+Q*change0+12.99*D)
 der=82*norm(P)+norm((Q+R)*B*(Y+B/2)+cp.sqrt(816.942)*B*cp.sqrt((y+B/2)**2+3*h))
 local=.0005*(mean+cp.sqrt(.002)*der)
"""
exec(src.replace(' M=trap',code+' M=trap'))
if __name__=='__main__':
 dev=cp.asarray(host.load(root/'research051/dev.npy'))
 for j in range(2):
  t=time.time()
  out=cp.asnumpy(cp.concatenate([screen(x) for x in cp.split(dev,4)]))
  print(time.time()-t,host.quantile(out,[0,.5,1],axis=0))
 host.savetxt(root/'research051/quick.csv',out,delimiter=',')

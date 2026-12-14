from harm import *
src=(here.parent/'research134/search.py').read_text().split("if __name__")[0].replace('from layout import *','').replace('here/','here.parent/"research134"/').replace('base=(C','f=f+lam*np.array(list(symbols()),float)\n base=(C')
exec(src)
for lam in [1,2,3]:
 print('weight',lam)
 z=solve(162,301)
 np.savez(here/('joint%d.npz'%lam),Z=z)

from grid import *
import sys
src=(here.parent/'research134/search.py').read_text().split("if __name__")[0].replace('from layout import *','')
exec(src)
for c in map(int,sys.argv[1:]):
 print(c/9)
 z=solve(c,201)
 np.savez(here/('q%d.npz'%c),Z=z)

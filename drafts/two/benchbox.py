exec(open('field.py').read().split('base=d.setup')[0])
from boxes import boxes as verify
t=time.time();print(verify(P[0]),time.time()-t)

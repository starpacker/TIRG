from p2_covariance_scan import *
c=2.3
g0=staircase(c);g=[(i,)for i in range(len(g0))]
def cov(g):
 return [(sum(g0[j][0]for j in v),sum(g0[j][0]*g0[j][1]for j in v)/sum(g0[j][0]for j in v))for v in g]
print('start',rough_groups(c,cov(g)),len(g),flush=True)
for it in range(len(g0)-1):
 opts=[g[:i]+[g[i]+g[i+1]]+g[i+2:]for i in range(len(g)-1)]
 z,g=min(((rough_groups(c,cov(h)),h)for h in opts),key=lambda v:v[0])
 print('MERGE',len(g),z,g,flush=True)

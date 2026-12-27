"""Bound top C action by ordered tensor Jensen; past multiplication via creation/annihilation norms.
Floating screen; no interval proof, no signed cross-group cancellation."""
from canonical_backward_bounded_cache import *
from itertools import combinations
def mult(w):
    return factorial(len(w))//prod(factorial(n) for n in Counter(w).values())
def run(t=.013,m=1.5):
    st=time.time();W=CanonicalDuhamel(RefChain(.001));mons=build_mons(W);vv=1/(K+m);delta=vv-1/q
    G=defaultdict(lambda:defaultdict(float))
    for word,v in mons.items():
       p=tuple((s,k)for s,k in word if s*.004<t);f=tuple((s,k)for s,k in word if s*.004>t)
       if f:
          for u,c in forward_wick(f,t).items():G[p][u]+=v*c
    hist=np.zeros(N)
    for i,kt in enumerate(map(tuple,M.keys)):
       hist[i]=sum(mult(w)*prod(vv[j] for j in w) for w,_ in triples(kt))
    def conv(w):
       if not w:return (((),1.),)
       i=w[0];r=w[1:];z=defaultdict(float)
       for u,c in conv(r):z[(i,)+u]+=c
       for j,k in enumerate(r):
          if i+k==N-1:
             for u,c in conv(r[:j]+r[j+1:]):z[u]+=c*delta[i]
       return tuple(z.items())
    total=0.;rows=[]
    for past,P in G.items():
       Q=defaultdict(float)
       for w,a in P.items():
          for u,c in conv(w):Q[u]+=a*c
       rank=max(map(len,Q));top=0.
       for w,a in Q.items():
          if len(w)!=rank or a==0:continue
          h=a/mult(w)
          for j,i in enumerate(w):
             if j and i==w[j-1]:continue
             u=w[:j]+w[j+1:]
             top+=factorial(rank+2)*mult(u)*prod(vv[k]for k in u)*hist[i]*h*h
       # c=-1/6, derivative rank; symmetrized ordered tensor coefficient has factor rank/6.
       # For rank6 factor 1, agreeing with the prior Cpsi1 Jensen. 
       top*=rank*rank/36
       scale=1.;n=rank+2
       for s,i in past:scale*=np.sqrt(vv[i])*(np.sqrt(n+1)+np.sqrt(n));n+=1
       weighted=np.sqrt(top)*scale;total+=weighted
       rows.append(dict(past=[[int(s),int(k)]for s,k in past],rank=rank,words=len(Q),top_rms=float(np.sqrt(top)),past_factor=float(scale),weighted=float(weighted)))
    out=dict(scope='top C action only, diagnostic float tensor Jensen upper, no lower ranks',t=t,rows=rows,total=float(total),elapsed=time.time()-st)
    print(out,flush=True);(here/f'canonical_backward_top_jensen_{t:.3f}.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run(float(os.environ.get('TIRG_T','.013')))

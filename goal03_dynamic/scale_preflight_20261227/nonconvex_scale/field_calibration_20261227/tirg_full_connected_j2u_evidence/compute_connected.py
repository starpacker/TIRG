from connected_trees import graphs
from functools import lru_cache
from itertools import product,permutations
from collections import defaultdict,Counter
from fractions import Fraction as F
import argparse,json,time,math

class I:
 def __init__(self,l=0,u=None):self.l=F(l);self.u=self.l if u is None else F(u);assert self.l<=self.u
 def __add__(self,o):
  o=o if isinstance(o,I)else I(o);return I(self.l+o.l,self.u+o.u)
 __radd__=__add__
 def __neg__(self):return I(-self.u,-self.l)
 def __sub__(self,o):return self+-o
 def __mul__(self,o):
  o=o if isinstance(o,I)else I(o);v=[self.l*o.l,self.l*o.u,self.u*o.l,self.u*o.u];return I(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(self,o):return self*(1/F(o))

def momentum(edges,n,external):
 parent=list(range(n))
 def find(x):
  while parent[x]!=x:parent[x]=parent[parent[x]];x=parent[x]
  return x
 tree=[];extra=[]
 for k,(a,b) in enumerate(edges):
  ra,rb=find(a),find(b)
  if ra!=rb:parent[ra]=rb;tree.append(k)
  else:extra.append(k)
 assert len(extra)<=1
 free=extra[0] if extra else None
 near=[[]for _ in range(n)]
 for k in tree:
  a,b=edges[k];near[a].append((b,k));near[b].append((a,k))
 ans=[]
 for k,(a,b) in enumerate(edges):
  if k==free:ans.append((1,(0,0,0)));continue
  seen={b};todo=[b]
  while todo:
   x=todo.pop()
   for v,l in near[x]:
    if l!=k and v not in seen:seen.add(v);todo.append(v)
  offset=tuple(sum(external[x][d]for x in seen if x<4)for d in range(3))
  slope=0 if free is None else int(edges[free][0] in seen)-int(edges[free][1] in seen)
  ans.append((slope,offset))
 # Verify incidence polynomial coefficient identity for all vertices.
 for v in range(n):
  m=sum((int(b==v)-int(a==v))*ans[k][0]for k,(a,b)in enumerate(edges));assert m==0
  q=tuple(sum((int(b==v)-int(a==v))*ans[k][1][d]for k,(a,b)in enumerate(edges))for d in range(3))
  assert q==(external[v]if v<4 else (0,0,0)),(v,q,ans,edges)
 return free,ans

def patterns(resp,cov,n,early):
 edges=resp+cov;late=set(range(4))-set(early);early=set(early);out=Counter()
 def cut(left):return sum(1<<k for k,(a,b)in enumerate(edges)if (a in left)!=(b in left))
 for order in permutations(range(4,n)):
  for split in range(n-4+1):
   pre=order[:split];post=order[split:];pos={a:i for i,a in enumerate(pre)};pos.update({a:split for a in early});pos.update({a:split+1+i for i,a in enumerate(post)});pos.update({a:n+1 for a in late})
   if any(pos[a]>=pos[b] for a,b in resp):continue
   pm=[];left=set()
   for a in pre:left.add(a);pm.append(cut(left))
   left|=early;hm=[cut(left)]
   for a in post:left.add(a);hm.append(cut(left))
   assert all(pm+hm)
   out[(tuple(sorted(pm)),tuple(sorted(hm)))]+=1
 return out

def main():
 p=argparse.ArgumentParser();p.add_argument('--R',type=int,default=3);p.add_argument('--r',default='1');p.add_argument('--nj',type=int,default=2);p.add_argument('--nu',type=int,default=1);p.add_argument('--progress',action='store_true');p.add_argument('--mixed',action='store_true');p.add_argument('--classes',action='store_true');p.add_argument('--free-p',default=None,help='comma-separated loop momentum; evaluate unmasked fixed loop p');args=p.parse_args();R=args.R;r=F(args.r);nj=args.nj;nu=args.nu;h=F(1,250)
 assert (nj,nu) in [(2,1),(2,0)];assert not args.mixed or nu==0
 fixed_p=tuple(map(int,args.free_p.split(','))) if args.free_p else None;assert fixed_p is None or (len(fixed_p)==3 and nu==1)
 n=4+nj+nu; modes=tuple(p for p in product(range(-R,R+1),repeat=3)if sum(x*x for x in p)<=R*R);WS=set(modes);K=lambda p:9*sum(x*x for x in p);neg=lambda p:tuple(-x for x in p)
 b=(1,1,0);c=(1,2,0);external=[b,neg(b),c,neg(c)]
 gg,stats=graphs(nj,nu); coeff=defaultdict(F);classcoeff=defaultdict(lambda:defaultdict(F));classstats=Counter();graphs_used=0;loops_used=0;time_patterns=0;max_patterns=0
 # Group by exact tuple of after-cut rates, then evaluate convolution kernel once.
 for gi,((resp,cov),mult) in enumerate(sorted(gg.items())):
  edges=resp+cov;free,flow=momentum(edges,n,external); inputs=[]
  cyc=[i for i,(s,q) in enumerate(flow) if s]; cnodes={a for i in cyc for a in edges[i]}; ctype=''.join(sorted('J' if a<4+nj else 'U' for a in cnodes)); ncov=sum(i>=len(resp) for i in cyc); zero=any(s==0 and q==(0,0,0) for s,q in flow); cl=f'{ctype or "tree"}_cov{ncov}_zero{int(zero)}'
  for j in range(4,4+nj):
   ii=[i for i,(a,b)in enumerate(resp)if b==j]+[len(resp)+i for i,(a,b)in enumerate(cov)if a==j or b==j];assert len(ii)==2;inputs.append(ii)
  pp=patterns(resp,cov,n,[0,1]);mm=patterns(resp,cov,n,[2,3]);pat=Counter(pp);pat.subtract(mm);pat={x:v for x,v in pat.items()if v};max_patterns=max(max_patterns,len(pat));
  masks={m for pre,post in pat for m in pre+post}; bits={m:[i for i in range(len(edges))if m>>i&1]for m in masks}
  valid=0
  for P in ([fixed_p] if fixed_p is not None else modes) if free is not None else [(0,0,0)]:
   mom=[tuple(s*P[d]+q[d]for d in range(3))for s,q in flow]
   if fixed_p is None and any(m not in WS for m in mom):continue
   kk=[K(m)for m in mom];num=mult
   if args.mixed:num*=sum(kk[i]+kk[j] for i,j in inputs)
   else:
    for i,j in inputs:num*=-(kk[i]+kk[j])
   if nu:num*=-1
   if not num:continue
   valid+=1;loops_used+=1
   # q = qint / r.denominator; rates same denominator.
   qint=[k*r.denominator+r.numerator for k in kk];covden=math.prod(qint[len(resp):])*(6 if nu else 2 if args.mixed else 1);covnum=num*r.denominator**len(cov)
   cuts={m:sum(qint[i]for i in b)for m,b in bits.items()}
   for (pre,post),multpat in pat.items():
    den=covden*math.prod(cuts[m]for m in pre);nnum=covnum*multpat*r.denominator**len(pre)
    key=tuple(sorted(cuts[m]for m in post));term=F(nnum,den);coeff[key]+=term;time_patterns+=1
    if args.classes:classcoeff[cl][key]+=term
  if valid:graphs_used+=1;classstats[cl]+=valid
  if args.progress and gi%50==49:print(f'graph {gi+1}/{len(gg)} loops={loops_used} groups={len(coeff)}',flush=True,file=__import__('sys').stderr)
 coeff={k:v for k,v in coeff.items()if v}
 @lru_cache(None)
 def ex0(l):
  x=F(l,r.denominator)*h
  if x>=20:
   # Rigorous range reduction for high unmasked symbol diagnostics.
   k=0
   while x>1:x/=2;k+=1
   t=F(1);y=t;prev=y
   for j in range(1,81):t*=(-x)/j;prev=y;y+=t
   z=I(prev,y);sc=10**80
   for j in range(k):
    z=z*z;lo=z.l*sc;hi=z.u*sc;z=I(F(lo.numerator//lo.denominator,sc),F(-((-hi.numerator)//hi.denominator),sc))
   return z
  t=F(1);y=t;prev=y
  # degree 80 safe for R3/R4; alternating tail decreasing after that.
  for j in range(1,81):t*=(-x)/j;prev=y;y+=t
  assert x<80;return I(prev,y)
 @lru_cache(None)
 def kernel(l):
  if l[0]==l[-1]:return ex0(l[0])*(h**(len(l)-1)/math.factorial(len(l)-1))
  return (kernel(l[:-1])-kernel(l[1:]))/F(l[-1]-l[0],r.denominator)
 scale=10**30;lo=0;hi=0;approx=0.0
 for k,v in coeff.items():
  z=kernel(k)*v; l=z.l*scale;u=z.u*scale;lo+=l.numerator//l.denominator;hi+=-((-u.numerator)//u.denominator);approx+=float((z.l+z.u)/2)
 classes={}
 if args.classes:
  for cl,d in sorted(classcoeff.items()):
   a0=b0=0
   for k,v in d.items():
    if not v:continue
    z=kernel(k)*v; l=z.l*scale;u=z.u*scale;a0+=l.numerator//l.denominator;b0+=-((-u.numerator)//u.denominator)
   classes[cl]={'interval':[str(F(a0,scale)),str(F(b0,scale))],'decimal':[a0/scale,b0/scale],'assignments':classstats[cl],'groups':sum(bool(v)for v in d.values())}
 out=dict(fixed_unmasked_loop=fixed_p,classes=classes,R=R,r=str(r),h=str(h),nj=nj,nu=nu,mixed=args.mixed,modes=len(modes),graph_stats=stats,graphs_used=graphs_used,loop_assignments=loops_used,signed_time_patterns=time_patterns,max_patterns=max_patterns,rate_groups=len(coeff),exp_cache=ex0.cache_info().currsize,kernel_cache=kernel.cache_info().currsize,coefficient_interval=[str(F(lo,scale)),str(F(hi,scale))],decimal_interval=[lo/scale,hi/scale],approx_sum=approx)
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()

"""Fifth-degree check by reversing the exposures and matching attainable survivors."""
from rank import *
from itertools import combinations,permutations,product
from collections import defaultdict
def candidates():
    # At most one pair is contracted. At least one of the camera legs must survive.
    pairs=defaultdict(list)
    for i,j in combinations_with_replacement(range(123),2):
        pairs[qk.w[i]+qk.w[j]].append((i,j))
    targets=set()
    for a in set(s.legs):
        x=qk.id0[a]
        for u,p in tuple(pairs.items()):
            for i,j in p:
                for k,l in pairs.get(-qk.w[x]-u,()):
                    if j<=k:targets.add(bytes(sorted((x,i,j,k,l))))
    assert all(sum(qk.w[i] for i in T)==0 and qk.mom(T)==zero for T in targets)
    return {T:qk.canon(T) for T in sorted(targets)}
@cache
def masks(n,r):
    return [(p,tuple(i for i in range(n) if i not in p)) for p in combinations(range(n),r)]
def split_old(S,r):
    for I,J in masks(len(S),r):
        yield bytes(S[i] for i in J),bytes(S[i] for i in I)
def allowed(states,E,M):
    index=defaultdict(lambda:defaultdict(list))
    ranks=[5-len(E)-len(M)+2*i for i in range(len(E)+len(M)+1)]
    for H,g in states.items():
        q=qk.enc(H)
        for x,n in Counter(q).items():
            S=q.replace(bytes([x]),b'',1)
            for b in range(min(len(S),3)+1):
                for (A,C0),mass in Counter(split_old(S,b)).items():
                    for d in ranks:
                        r=d-len(A)
                        if 0<=r<=3-b:index[d,r][A].append((x,C0,g,n*mass))
    return index
def undo(T,X):
    y={T:F(1)}
    for i in X:
        z=Counter()
        j=122-i
        for H,v in y.items():
            if i in H:z[H.replace(bytes([i]),b'',1)]+=v
            z[bytes(sorted(H+bytes([j])))]+=v*F(500*(1+H.count(j)),qk.q[j])
        y=z
    return y
@lru_cache(35000)
def check_vertex(x,C,U):
    assert qk.w[x]+sum(qk.w[i] for i in C)==sum(qk.w[i] for i in U)
    return s.vertex(qk.X[x],qk.dec(C),qk.dec(U))
@cache
def freq(H):return F(qk.rate(H),500)
def match(states,targets,E,M):
    lookup=allowed(states,E,M)
    lengths=defaultdict(list)
    for d,r in lookup:lengths[d].append(r)
    out=Counter()
    selected={}
    E1,M1=qk.enc(E),qk.enc(M)
    for T,label in targets.items():
        if len(E1)+len(M1)>=2 and not any(i in T for i in E1+M1):continue
        for X,v in undo(T,E1).items():
            for Y,w in undo(X,M1).items():
                d=len(Y)
                if d not in lengths:continue
                for r in lengths[d]:
                    idx=lookup[d,r]
                    visited=set()
                    for A,U in split_old(Y,r):
                        if A in visited or A not in idx:continue
                        visited.add(A)
                        for x,C0,group,n in idx[A]:
                            b=check_vertex(x,C0,U)
                            if not b:continue
                            h=w*v*b*n
                            for early,R,T0,p in group:
                                if early is None:y=p*h
                                elif early:y=s.fil((freq(X),),T0+(freq(Y),))*(p*h)
                                else:y=s.fil(R+(freq(Y),),T0)*(p*h)
                                out[label]+=y
    freq.cache_clear()
    return out
def run():
    install()
    data=json.loads((folder/'five.json').read_bytes())
    targets=candidates()
    print('reverse targets',len(targets),file=sys.stderr,flush=True)
    acc=Counter()
    for k,states in src.inputs().items():
        E,M=k
        out=match(states,targets,E,M)
        for label,v in out.items():acc[label]+=v
        print('reverse',len(E),len(M),len(out),file=sys.stderr,flush=True)
    table={bytes.fromhex(h):(F(l),F(r)) for tag,h,l,r in data['rows']}
    assert set(acc)<=set(table) and len(table)==10745
    for H,(a,b) in table.items():
        if H in acc:
            x=acc[H]
            assert a<=F(x.a,c.SCALE)<=F(x.b,c.SCALE)<=b
        else:assert a==b==0
    return dict(reverse_targets=len(targets),reachable=len(set(targets.values())),
                total=len(table),reverse_nonzero=sum(b.a*b.b>0 for b in acc.values()),
                all_enclosed=True)
if __name__=='__main__':print(json.dumps(run(),indent=1))

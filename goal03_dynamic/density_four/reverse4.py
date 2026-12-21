"""Backward quartic projection. Index only surviving old legs attainable from a source."""
from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_static'))
from reverse import *
def inputs():
    waves=defaultdict(lambda:defaultdict(list))
    stat=Counter()
    G=s.groups_cache()
    H=tuple(sorted(legs))
    scale=sum(w*s.fil(a,b) for (a,b),w in base(G).items())*F(1,rate(H))
    for X,z in first(H).items():stat[X]+=scale*z
    for key,w in G.items():
        E,M,T=s.words(key)
        S=tuple(sorted(T+M))
        q1,q2=rate(S),rate(T)
        for X,v in first(S).items():
            t=rate(X)
            waves[E,()][X].append((False,(q1,t),(q2,),w*v))
            f=s.fil((q1,t),(q2,))*(w*v)
            for A,u in insert(X,E).items():stat[A]+=f*u
        for X,v in first(T).items():
            t=rate(X)
            waves[E,M][X].append((True,(),(q2,t),w*v))
            for Y,u in insert(X,M).items():
                q3=rate(Y)
                waves[E,()][Y].append((False,(q3,),(q2,t),w*v*u))
                f=s.fil((q3,),(q2,t))*(w*v*u)
                for A,b in insert(Y,E).items():stat[A]+=f*b
    for A,v in stat.items():
        if A:waves[(),()][A].append((None,(),(),v*F(1,rate(A))))
    return waves
def available(states):
    view={}
    for S in states:
        for x in set(S):
            for A,C0 in splits(remove(S,(x,)),3):
                view[A]=max(view.get(A,-1),3-len(C0))
    return view
def reverse_tree(states,targets,E,M):
    use=available(states)
    maxn=max(len(k)+v for k,v in use.items())
    idx=defaultdict(list)
    def add(Z,tag,z):
        if len(Z)>maxn:return
        seen=set()
        for A,R in splits(Z,3):
            if A not in seen and len(R)<=use.get(A,-1):
                seen.add(A)
                idx[A].append((R,tag,z))
    for H,label in targets.items():
        for X,v in s.reverse(H,E):
            if M:
                for Y,w in s.reverse(X,M):add(Y,(label,rate(X)),v*w)
            else:add(X,(label,None),v)
    s.reverse.cache_clear()
    return idx
def project(S,tree):
    y=Counter()
    for i,x in enumerate(S):
        for A,C0 in splits(S[:i]+S[i+1:],3):
            for R,(label,q0),v in tree.get(A,()):
                if len(C0)+len(R)<=3:
                    z=c.exactvertex(x,C0,R)
                    if z:y[label,c.exactrate(A)+c.exactrate(R),q0]+=z*v
    return y
def run():
    install()
    targets={}
    # List ordered (i,j,k,l) by forcing the fourth leg, keeping sorted order.
    for a,b,d in combinations_with_replacement(order,3):
        e=neg(total((a,b,d)))
        if e in q and d<=e:
            k=(a,b,d,e)
            targets[k]=canon(k)
    acc=Counter()
    for (E,M),states in inputs().items():
        tree=reverse_tree(states,targets,E,M)
        for S,group in states.items():
            for (label,q3,q4),z in project(S,tree).items():
                if not z:continue
                for early,R,T,v in group:
                    if early is None:acc[label]+=v*z
                    elif early:acc[label]+=s.fil((q4,),T+(q3,))*(v*z)
                    else:acc[label]+=s.fil(R+(q3,),T)*(v*z)
        del tree
        c.exactvertex.cache_clear()
    ref=json.loads((folder/'four.json').read_bytes())
    table={tuple(tuple(x) for x in H):(F(a),F(b)) for name,H,a,b in ref['rows']}
    assert set(acc)<=set(table)==set(targets.values()) and len(targets)==ref['targets']
    for H,(a,b) in table.items():
        if H not in acc:assert a==b==0
        else:
            v=acc[H]
            assert a<=F(v.a,c.SCALE)<=F(v.b,c.SCALE)<=b
    return dict(targets=len(targets),orbits=len(table),reverse_nonempty=len(acc),
                nonzero=sum(v.a*v.b>0 for v in acc.values()),all_enclosed=True)
if __name__=='__main__':print(json.dumps(run(),indent=1))

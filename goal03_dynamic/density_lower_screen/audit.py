from diagonal import *
def reverse():
    W=z.weights()
    counts=Counter();matches=[]
    def allowed(t):
        return {tuple(sorted(k for k,r in zip(z.legs,t)if r<=j))for j in range(max(t))}
    def active(t):
        return {k for k,r in zip(z.legs,t)if r<max(t)}
    for t,w in W.items():
        y=tuple(max(t)-r for r in t)
        y=y[:2]+tuple(sorted(y[2:]))
        assert W[y]==-w
        if t>y:continue
        if allowed(t)&allowed(y):matches.append(t)
        label=''.join(sorted('acd'[z.legs.index(i)]for i in active(t)&active(y)))
        counts[label]+=1
    assert sum(counts.values())==30 and not matches
    return dict(common_early=len(matches),possible_final_mark=dict(counts))
def audit():
    a=[json.loads((home/f'count{i}.json').read_bytes())for i in range(4)]
    def row(d):
        val=[sum(u[k]for t,u in d.items()if t!='all')for k in range(7)]
        assert val==d['all']
        return val
    s=list(map(sum,zip(*map(row,a))))
    assert s[-1]==reference()
    assert all(v==0 for v in a[-1]['4'])
    print(s)
    output('all',dict(ordered=s,mirror=reverse()))
if __name__=='__main__':audit()

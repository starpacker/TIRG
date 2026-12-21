"""Reprice the same velocity estimates with certified Lyapunov inputs, no new data."""
import json
from fractions import Fraction as F
from weighted import estimate,read,rt,out
from history import semigroup,indices

def main():
    lyap=read('tail/lyapunov.json')
    extra={p: F(lyap[str(p)]['decimal']) for p in range(6,13)}
    assert all(v>=F(lyap[str(p)]['upper']) for p,v in extra.items())
    baseline=read('six_defect/weighted.json')
    data=estimate(extra)
    hist=read('six_defect/history.json')['mode']
    for k in indices:
        prev=baseline['mode'][str(k)]
        cur=data['mode'][k]
        for before,after in zip(prev,cur):
            assert F(after['upper'])<=F(before['upper'])
            after['ratio']=out(F(after['upper'])/F(before['upper']))
        for row in hist[str(k)]:
            w=rt(semigroup(row['l'],[F(a['upper']) for a in cur]))
            x,z=F(row['legs']),F(row['drift'])
            row.update(velocity=out(w),velocity_history_upper=out(w*x),
                       reverse_history_upper=out((2*w+z)*x))
    data['history']=hist
    return data

if __name__=='__main__':
    print(json.dumps(main(),indent=2))

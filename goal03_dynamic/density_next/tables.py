"""Source intervals in full Wick coordinates; never add this twice to a partial budget."""
from endpoint import *
X=tuple(sorted(modes))
idx={x:i for i,x in enumerate(X)}
assert idx[zero]==61
def word(v):return bytes(idx[a]for a in v)
def entries(groups):
    return [[word(v).hex(),str(a),str(b)]for (k,v),(a,b)in sorted(groups.items())if k=='all']
def full_wick(rows,scale=10**31):
    # Return micro-units times scale, i.e., coefficient times (10^6 * scale).
    M=F(m,1000)
    out={}
    for h,l,r in rows:
        u=bytes.fromhex(h)
        for j,val in [(0,3/M**2),(2,6/M),(4,F(1))]:
            v=bytes(sorted(u+bytes([61])*j))
            assert v not in out
            s=val*scale*unit
            out[v]=(int(l)*s//1,ceil(int(r)*s))
    return out
def source(scale=10**31):
    return full_wick(json.loads((here/'coeff.json').read_bytes()),scale)
def compute():
    raw=coeffs()
    x=summarize(raw)
    rows=entries(x)
    allrows=full_wick(rows)
    y=report(raw,x)
    y.update(max_source_width=max(v-u for u,v in allrows.values()),grid=grid,full_wick=len(allrows))
    assert max(abs(s)for v in allrows.values()for s in v)<2**127
    return y,rows
if __name__=='__main__':
    y,rows=compute()
    for name,val in [('endpoint',y),('coeff',rows)]:
        p=here/(name+'.json')
        if '--write' in sys.argv:
            with p.open('x',encoding='utf8')as f:
                if name=='endpoint':json.dump(val,f,indent=1)
                else:f.write('[\n'+',\n'.join(json.dumps(v)for v in val)+'\n]')
                f.write('\n')
        else:assert json.loads(p.read_bytes())==json.loads(json.dumps(val))
    print(y['ranges']['all'],y['max_source_width'])

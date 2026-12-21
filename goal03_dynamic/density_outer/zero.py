"""Original 8,417,833-row spectral source, recomputed at k=0."""
from joint import *
def start(space,scratch,data):
    assert meta==json.loads((space/'head.json').read_bytes())
    tab=read('density_reprice/cross')
    assert tab['grid']==amp and tab['dual_grid']==P and tab['column_grid']==Q
    fmt=Struct('=16s16sH')
    mult=P//amp
    hist=Counter()
    seen=Counter()
    matched={}
    C0=defaultdict(list)
    total=n=0
    c0=[0]*ncol
    c1=[0]*ncol
    for i in range(128):
        d={}
        for key,word,n0 in fmt.iter_unpack((scratch/('d'+str(i))).read_bytes()):
            z=int.from_bytes(word,'little',signed=True)
            f=1487*key[0]+sum(q[j-1]for j in key[1:]if j)
            assert f!=R*500 and key not in d
            hist[f]+=z*z;seen[f]+=1
            if key in data:
                assert key not in matched and data[key][2]==i and data[key][1]==n0 and data[key][3]*500==f
                matched[key]=z
            delta=f-R*500
            sign=1 if (z>=0)==(delta>0) else -1
            y0=sign*isqrt(500*(z*mult)**2//abs(delta))
            y1=sign*(isqrt(500*delta*(z*mult*10)**2)//(10*delta+f)) if delta>0 else y0
            d[key]=(y0,y1,delta)
        for key,k,v in SM.iter_unpack((space/f'p{i}').read_bytes()):
            total+=v*v
            n+=1
            if key in d:
                y0,y1,delta=d[key]
                assert k*delta<0
                c0[abs(k)-1]+=y0*v
                c1[abs(k)-1]+=y1*v
                if key in data:C0[key].append((abs(k)-1,v))
    assert total==meta['norm2'] and n==meta['entries']
    assert sorted([v,seen[v],hist[v]]for v in hist)==tab['histogram']
    assert c1==tab['dot']
    L=sum(F(x*500,(R*500-a)*amp*amp)for a,x in hist.items() if a<R*500)
    H=sum(F(500*x,amp*amp*(a-R*500))for a,x in hist.items() if a>R*500)
    return matched,H-L,ebound(H+L,tab['rows']),c0,C0
if __name__=='__main__':
    solve='--solve'in sys.argv
    result,x,vec=run(Path(sys.argv[1]),Path(sys.argv[2]),solve,start)
    print(json.dumps(result,indent=1))
    if '--write'in sys.argv:
        for name,d in [('zero_solution',x),('zero_centers',vec),('zero',result)]:
            with (here/(name+'.json')).open('x',encoding='ascii')as f:json.dump(d,f,indent=1 if name!='zero_solution'else None);f.write('\n')
    else:assert result==read('density_outer/zero')

"""Isolate signatures and envelope mass in new high-frequency bins."""
from plan import *
import gzip
def subset(api,cam,words,work,save=False):
    st=time.process_time()
    data=[list(inputs(cam,i))for i in (1,-1)]
    print('loaded',cam,time.process_time()-st,flush=True)
    out=parse(words,solve(api,words,data))
    del data
    print('contracted',cam,time.process_time()-st,flush=True)
    for tag,v in out.items():
        c,a=masses(v)
        dep=json.loads((home.parent/'density_hist_seven'/(cam+'.json')).read_bytes())[tag]
        for j in range(7,16):
            if (7,2*j)in c:assert dep['nums'][j]==c[7,2*j]
        print(tag,[(d,round(sum(x for (k,j),x in c.items()if k==d)/(3*S**4),7),
                    round(sum(x for (k,j),x in a.items()if k==d)/(3*S**4),7))for d in range(7,13)],flush=True)
    p=work/(cam+'.json.gz')
    data=[[h,o,x,y,z,*other[2:]] for (h,o,x,y,z),other in zip(out['plus'],out['minus'],strict=True)]
    assert all(h==u[0]and o==u[1]for (h,o,*_),u in zip(data,out['minus'],strict=True))
    if p.is_file():assert json.loads(gzip.decompress(p.read_bytes()))==data
    elif save:
        with p.open('xb')as f:f.write(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
if __name__=='__main__':
    dest=Path(sys.argv[1])
    cutoff=[int(x)for x in sys.argv[2].split(',')]
    if len(cutoff)==1:cutoff*=6
    words=list(extend(dict(zip(range(7,13),cutoff,strict=True))))
    assert all(1487*len(k)+4500*power(k)>72000 for k in words)
    with module()as api:
        for c in sys.argv[3]:subset(api,c,words,dest,'--save'in sys.argv)

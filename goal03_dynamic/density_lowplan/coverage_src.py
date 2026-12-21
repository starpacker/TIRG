"""Control coverage of the returned source. An allocation diagnostic only."""
from pathlib import Path
import os,sys,gzip,json
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_overlap'))
import source as s
from source import c,prod,F,Counter
assert __debug__ and s.base==home.parent/'density_overlap'
def inputs():
    with gzip.open(home.parent/'density_self'/'returned.json.gz','rt')as fp:
        data={bytes.fromhex(h):(x,y)for h,x,y in json.load(fp)}
    trial={bytes.fromhex(h):int(x) for h,x in s.read('density_overlap/trial')}
    assert len(data)==11591 and len(trial)==9010
    assert s.read('density_self/returned')['scale']==10**28
    assert s.P==10**31
    return data,trial
def mass(H):
    return (c.mul(H)*500**(len(H)+1)/(c.orbit(H)*prod(c.q[i] for i in H)*c.rate(H)))
def split():
    data,trial=inputs()
    def field(H):
        l,r=data[H]
        return max(abs(l),abs(r))**2/10**56*mass(H)
    missing=sorted(data.keys()-trial.keys(),key=lambda H:(-field(H),H))
    return trial,data,missing,field
def run():
    trial,data,missing,field=split()
    by={}
    for n in range(2,6):
        rows=[H for H in missing if len(H)==n]
        count=sum(len(H)==n for H in data)
        by[n]=dict(source=count,overlap=count-len(rows),missing=len(rows),
           uncovered_negative=sum(field(H)for H in rows)**.5)
    estimates={}
    for k in (0,50,100,200,300,500,750,1000,1500,2000,3000,4000,5000,len(missing)):
        if k>len(missing):continue
        m=9012+k
        count=sum(sum(len(c.replacement(c.w[x],3))for x in set(H))for H in missing[:k])
        estimates[k]=dict(negative_not_in_span=sum(field(H)for H in missing[k:])**.5,
            additional_cubic_candidates=count,dense_G_MiB=round(8*m*m/2**20,2))
    return dict(scope='input coverage only, before action',by_rank=by,missing=len(missing),
         old_control_degrees=Counter(map(len,trial)),candidates=estimates)
if __name__=='__main__':print(json.dumps(run(),indent=1))

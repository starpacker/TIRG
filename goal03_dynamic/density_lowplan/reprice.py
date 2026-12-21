"""Integer recheck with signed spectral scratch in a separate destination."""
from coverage_src import *
from importlib import util
import zlib,tempfile
spec=util.spec_from_file_location('tirg_overlap_integer',s.base/'exact.py')
exact=util.module_from_spec(spec)
spec.loader.exec_module(exact)
assert exact.jo is s.jo
class Routes:
    # Never open the upstream scratch for writing.
    def __init__(self,source,destination):
        self.src=source
        self.dst=destination
        assert source.resolve()!=destination.resolve()
    def __truediv__(self,name):
        if name.isdigit():
            assert 0<=int(name)<s.jo.NFILES
            return self.src/name
        assert name=='top.json' or (name[0]=='d' and 0<=int(name[1:])<128)
        return self.dst/name
def certify(source,destination,cols,trial,meta,diagnostic):
    data,old=inputs()
    assert list(old)==cols and len(trial)==len(cols)==meta['controls']
    assert meta['size']==sum((source/str(i)).stat().st_size for i in range(s.jo.NFILES))
    units=s.P//10**28
    bins=[dict()for _ in range(s.jo.NFILES)]
    for H,(a,b)in data.items():
        assert a<=b and H==c.canon(H) and c.mom(H)==c.zero and 2<=len(H)<=5
        bins[zlib.crc32(H)%len(bins)][H]=a*units
    width=units*max(b-a for a,b in data.values())
    meta=meta.copy()
    meta['old_source_width']=meta['source_width']
    meta['returned_orbits']=len(data)
    meta['source_width']+=width
    old_records=s.jo.records
    seen=Counter()
    def records(fp):
        j=int(Path(fp.name).name)
        add=bins[j].copy()
        assert not seen['file',j]
        seen['file',j]=1
        for H,i,b in old_records(fp):
            if i==len(cols):
                if H in add:
                    b+=add.pop(H)
                    seen['overlap']+=1
            yield H,i,b
        seen['new']+=len(add)
        for H,b in add.items():yield H,len(cols),b
    if diagnostic:
        assert destination.is_dir() and not any((destination/('d'+str(i))).exists()for i in range(128))
        assert not (destination/'top.json').exists()
        if '--diagnostic' not in sys.argv:sys.argv.append('--diagnostic')
    s.jo.records=records
    try:
        answer=exact.certify(Routes(source,destination),cols,meta,trial)
    finally:
        s.jo.records=old_records
    assert seen['overlap']+seen['new']==len(data)
    assert answer['output_orbits']==s.read('density_overlap/checked')['output_orbits']
    meta['new_source_rows']=seen['new']
    meta['source_orbits']+=seen['new']
    meta['overlapping_source_rows']=seen['overlap']
    for key in ('history','joint','partial_lower','other_histories_unpriced'):
        answer.pop(key)
    answer['scope']='Overlap source plus returned 2..5 source only. Higher residuals and histories are not included.'
    return answer
def run():
    trial=s.read('density_lowplan/trial')
    coeff,cols=s.selection()
    diagnostic='--diagnostic'in sys.argv
    with tempfile.TemporaryDirectory(prefix='tirg-low-cert-') as tmp:
        tmp=Path(tmp)
        if '--scratch'in sys.argv:
            source=Path(sys.argv[sys.argv.index('--scratch')+1])
            meta=s.read('density_overlap/checked')['source']
        else:
            source=tmp/'columns'
            source.mkdir()
            meta=s.assemble(source,cols,coeff)
        destination=Path(sys.argv[sys.argv.index('--diagnostic')+1])if diagnostic else tmp
        return certify(source,destination,cols,trial,meta,diagnostic)
if __name__=='__main__':print(json.dumps(run(),indent=1))

"""Joint update for the return of v7 and the second sixth-rank response."""
from staged_transfer import *
def load_change(name):
    assert s.read(name+('/checked' if name=='density_seven_low' else '/returned'))['scale']==grid
    return pl.source(here.parent/name/'returned.json.gz')
def batch(sources,label='joint',write=False):
    filename=here/(label+'_control.json.gz')
    trial=None if write else {bytes.fromhex(h):x for h,x in json.loads(gzip.decompress(filename.read_bytes()))}
    note,inc,x=update(*sources,trial=trial)
    r.compress(filename,x,write)
    r.compress(here/(label+'_residual.json.gz'),inc,write)
    note['before_correction']=pl.full(*sources)[0]
    return note
if __name__=='__main__':
    names=['density_seven_low','density_second']
    ans=batch([load_change(h)for h in names],write='--write'in sys.argv)
    print(json.dumps(dict(inputs=names,**ans),indent=1))

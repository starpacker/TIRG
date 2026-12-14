from pathlib import Path
root=Path(__file__).resolve().parents[1]
text=(root/'research224/run.py').read_text()
a,b=text.split('def root_chart',1)
exec(a)
def partition(t,parity):
 bad=np.where(~t)[0]
 head=t.copy()
 if len(bad)%2!=parity:
  if not len(bad):return t[None,:]
  head[bad[-1]]=True
 ix=np.where(~head)[0]
 start=ix[-1]+1 if len(ix) else 0
 cand=np.tile(head,(113-start,1))
 cand[1:,start:]^=np.eye(112-start,dtype=bool)
 idx=np.flatnonzero((cand==t).all(1))
 assert len(idx)==1
 return np.vstack((cand[idx],np.delete(cand,idx,axis=0)))
s='def root_chart'+b
s=s.replace('flags=group(t)','flags=partition(t,parity)').replace('assert np.array_equal(flags,ref[:,:112])','assert all(np.array_equal(partition(row,parity).sum(0),flags.sum(0)) for row in flags)').replace("root/f'research221","root/f'research221")
s=s.replace("f'cell{idx}.npz'","f'p{parity}cell{idx}.npz'")
for parity in [0,1]:
 exec(s)

from pathlib import Path
here=Path(__file__).resolve().parent
s=(here.parent/'research100/run.py').read_text()
old="dif=np.einsum('ji,gik,kb->jbg',C,P-np.eye(3),C.T@alpha)"
new="""
 dif=np.empty((N,4,len(P)))
 for obs in range(4):
  take=np.array([t[obs] for _,t in saved])
  H=np.stack([np.arange(N)<64,(2*take-1)*(np.arange(N)>=48),C[:,1]],1)
  V=np.linalg.qr(H,mode='reduced')[0]
  assert np.max(abs(V@V.T@H-H))<1e-12
  dif[:,obs]=np.einsum('ji,gik,k->jg',V,P-np.eye(3),V.T@alpha[:,obs])
"""
assert old in s
exec(s.replace(old,new))

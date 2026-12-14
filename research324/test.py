from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research072/trial.py').read_text().split("if __name__")[0])
for i in range(8):
 for h in [.03,.02]:
  w=np.array([trial(i*2+j,h) for j in range(2)])
  np.save(here/('log%d_%d.npy'%(i,round(h*100))),w)
  a=logsumexp(w[:,:2],axis=1);b=logsumexp(w[:,2:],axis=1)
  print(i,h,np.tanh((a[0]-b[0])/2),np.tanh((logsumexp(a)-logsumexp(b))/2),flush=True)

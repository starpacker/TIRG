from pathlib import Path
old=Path(__file__).resolve().parents[1]/'research043'
src=(old/'threshold.py').read_text().rsplit('exec(src)',1)[0].replace("Path(__file__).with_name('run.py')","(old/'run.py')")
exec(src)
src=src.replace(' mu=g=k=', ''' anchor=ifft(fft(y**3+.738*y))
 mu=g=k=''').replace('  G=d/4','''  mu+=wt*avg(d/144*(2*anchor*Y**3-anchor**2))
  G=d/24*anchor*Y**2+d/4''').replace(' cubic=avg(', ' cubic=avg(d/72*anchor*e**3+').replace(' c2=avg(', ' c2=avg(d/24*anchor*y*e**2+')
exec(src)
v=np.loadtxt(here.parent/'research044/dev.csv',delimiter=',')
index={tuple(row[:4]):row for row in v}
v=np.array([index[tuple(row[:4])] for row in w])
assert np.all(w[:,:4]==v[:,:4])
print('diff',np.quantile(-w[:,10]/w[:,11]-v[:,6],[0,.5,1]))
print('mu',np.quantile(w[:,10]-v[:,4],[0,.5,1]))
q=np.loadtxt(old/'threshold.csv',delimiter=',')
print('gain',np.quantile(w[:,-1]/q[:,-1],[0,.5,1]),sum(w[:,-1]>q[:,-1]))

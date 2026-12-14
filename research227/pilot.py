from pathlib import Path
exec(Path(__file__).with_name('static.py').read_text().split('if __name__')[0])
x=np.load(here.parent/'research051/dev.npy')
a=np.concatenate([calc(cp.asarray(y)) for y in np.array_split(x,4)])
print(a.mean(0))
print(a.max(0))
print(np.quantile(a[:,0]+a[:,1]-a[:,2],[0,.05,.5,.95,1]))

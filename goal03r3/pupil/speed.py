from tiles import *
import cProfile,pstats
env=Pupil()
rng=np.random.default_rng(24394425)
x,g=draw(rng,64,True)
data=env.jet(x,g)
print('ready')
p=cProfile.Profile()
p.enable()
for j in range(10):
    co=coeffs(env,x,g,data)
p.disable()
pstats.Stats(p).sort_stats('cumtime').print_stats(24)
print('info')
for v in env.mats:print(v.shape,v.strides)
print(np.__version__)
print(weak.tables()[3].shape)
print(force.__file__)
try:
    from threadpoolctl import threadpool_info
    print(threadpool_info())
except ImportError:pass

from pathlib import Path
here=Path(__file__).resolve().parent
code144=(here.parent/'research144/test.py').read_text()
exec(code144.split('def seam')[0])
def continuation(x,u,e):
 delta=np.zeros(2)
 for ok,y in e:
  if not ok:
   delta+=np.array([radial(q[None],0.,y) for q in u])-radial(x,0.,y)
   continue
  states=np.concatenate([x,u])
  b,F,H=mix_front(states)
  noise=y-x-d*b[:1]
  points=states+d*b+noise
  c,G,J=mix_front(points)
  rev=states-points-d*c
  h=np.minimum(0.,H-J+(dot(noise,noise)-dot(rev,rev))/(4*d))
  delta+=h[1:]-h[0]
  x=y;u=points[1:]
 return delta
suffix=code144[code144.index('def inspect'):]
suffix=suffix[:suffix.index(' l=seam')]+' delta=continuation(x,u,e[64:])\n'+suffix[suffix.index(' raw='):]
exec(suffix)


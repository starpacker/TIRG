from pathlib import Path
root=Path(__file__).resolve().parents[1]
from geometry import *
src=(root/'research202/cert.py').read_text(encoding='utf-8-sig')
with threadpool_limits(limits=1):
 for camera,limit in [((1,2,0),'4.152'),((-2,-1,0),'3.898')]:
  best,pt,bound=constant(camera,24)
  assert bound<F(limit)
  print('camera, max grid ratio at, certified multiplication constant',camera,pt,bound,limit)
  scope={'__file__':str(Path(__file__).resolve())}
  ratio,upper=('0.84042','0.021881') if camera==(1,2,0) else ('0.83719','0.021798')
  exec(src.replace('4.694',limit).replace('.84709',ratio).replace('.022052',upper),scope)

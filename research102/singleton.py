from pathlib import Path
import tempfile
import numpy as np
here=Path(__file__).resolve().parent
for name in ('check','grid'):
 src=(here.parent/'research102'/f'{name}.py').read_text().split('v=np.array')[0]
 env={'__file__':__file__}
 exec(src,env)
 with tempfile.TemporaryDirectory() as td:
  env['here']=Path(td)
  for i in range(2):
   np.savetxt(Path(td)/f'film0_{i}.txt',[[8.,-200,.4,.3,8.]])
  if name=='check':
   p,a=env['calc'](0,0)
   assert abs(p-a)<1e-12
  else:assert np.max(np.abs(env['inspect'](0)))==0
print('singleton ok')

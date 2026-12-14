from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research325/coeff.py').read_text().split('exec(src)')[0])
basesrc=(root/'research320/orbit.py').read_text()
pre=src[:src.index('def extract')]
body=src[src.index('def extract'):src.index('for k,path')]
body=body.replace('y-old-d*mix_front(old)[0]','y-(1-d*Q)*old').replace('a0+d*mix_front(a0)[0]','(1-d*Q)*a0')
body=body.replace('conv(a0,dest)','conv(a0*mask0,dest*mask0)').replace('conv(dest,a0)','conv(dest*mask0,a0*mask0)').replace('conv(b0,b1)','conv(b0*mask0,b1*mask0)').replace('conv(b1,b0)','conv(b1*mask0,b0*mask0)')
body=body.replace('if j==0:', 'if j==0 and member==0:').replace('movie{index*2+j}','movie{index*32+member*2+j}').replace('research325/movie','research326/movie')
exec(pre)
exec(basesrc[basesrc.index('I=np.indices'):basesrc.index('for j in range(3)')].replace('range(32)','range(16)'))
exec(body)
import sys
idx=int(sys.argv[1])
data=collect(paths[idx//4])
count=8
ev=(root/'research325/test.py').read_text().split('exec((root/')[0]
exec(ev)
for member,mask0 in enumerate(phase):
 extract(data,idx%4,idx)
 for j in range(2):
  f=idx*32+member*2+j
  np.save(root/f'research326/log{f}.npy',[trial(f,h) for h in [.03,.02]])
 print(idx,member,flush=True)

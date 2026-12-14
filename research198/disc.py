from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research177/cert.py').read_text().split('print(loss')[0]
s=s.replace("'.678','2.521','.341','1.027','.0278','.04265'","'.72','3.34','.28622','1.0925','.05018','.04883'").replace('.08104','.07699').replace('.000120','.000083').replace('g*8/3','g*10/3')
exec(s.replace('.055200','.052433').replace('.016990','.015854'))
assert R('.226')*L/R('2.521')<g*5/12
assert R('131e-9')*L/R('2.521')+2*L*R('4e-9')<R('201e-9')
p=loss('.000034275','201e-9')
print(p)
assert p<R('.00301151')
import sys
sys.path.insert(0,str(root/'research178'))
exec((root/'research178/cert.py').read_text().split('if __name__')[0])
bound('.00301151','1.9845','4.2986',290,'.088',290)
exec((root/'research176/risk.py').read_text().split('if __name__')[0])
for n in [116,117,118]:
 print(n,(odd if n%2 else even)(n,1-R('.00301151')))


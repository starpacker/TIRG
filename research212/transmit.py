from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research203/check.py').read_text()
exec(s.replace('.052433','.052368').replace('.015854','.013783').replace('2.995e-8','1.949e-8'))
print(improved('.000017416'))
import sys
sys.path.insert(0,str(root/'research178'))
from cert import bound
def report(s,d):
 print(s,improved(s))
 assert improved(s)<R(d)
 bound(d,'1.9845','4.2986',290,'.088',290)
 for j in range(int(.3538/float(d))-1,int(.3538/float(d))+3):
  print(j,(odd if j%2 else even)(j,1-R(d)),flush=True)
exec((root/'research176/risk.py').read_text().split('if __name__')[0])
if __name__=='__main__':report('.000017416','.00201241')

from pathlib import Path
root=Path(__file__).resolve().parents[1]
for a in ['research287/check.py','research288/camera.py','research304/tail.py']:
 s=(root/a).read_text().replace('.229','.422').replace('.484','.761').replace('.371','.513')
 if 'camera' in a:
  s=s.replace('1.10','1.10').replace('3.24e-10','3.25e-10').replace('.001842','.00218')
 exec(s)
 if 'camera' in a:print('306 denominator',den+R('2.2')**2*loss)

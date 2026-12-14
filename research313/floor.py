from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research311/transfer.py').read_text().split('def phi')[0]
exec(s)
C=R('75.411')
for j in [18,20,22,24,26,28,30]:
 b=R(j)/10
 r=table[j]/(1-iv.exp(-R('.1')))
 print(j,C*iv.exp(b+R('.1')),C*R('1.25')**2*r*iv.exp(-b-R('.1')))

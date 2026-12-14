from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research313/floor.py').read_text().split('for j in')[0])
# E[min(d^-2,exp(5.4))] via layer cake
for l in [26,28,30]:
 z=iv.exp(R('1.8'))
 for i in range(8,l,2):
  z+=table[i]/(1-iv.exp(-R('.1')))*(iv.exp(R(i+3)/5)-iv.exp(R(i+1)/5))
 print(l,iv.sqrt(z),C*iv.sqrt(z))

from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parent
s=(root/'research176/summary.py').read_text().replace("here=Path(__file__).resolve().parent","here=root/'research176'").split('for eta in map')[0]
exec(s.replace('(1/3)','(5/12)').replace('np.sum(z)/3','np.sum(z)*5/12'))
for alpha in [2000,4800]:
 L=sum((1-D(float(i))).ln() for i in z)
 print(alpha,(1-((L-D(alpha).ln())/393216).exp())*5/12)

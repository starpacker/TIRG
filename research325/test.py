from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research072/trial.py').read_text().split("if __name__")[0]
s=s.replace('  A=np.minimum',"""  if not take:
   l=np.nonzero(p['sel']==j)[0][0]
   mat=np.zeros((4,len(x)))
   for a,b,z in zip(p['Ar'][l],p['Lr'][l],p['Sr'][l]):
    f=ok*np.exp(ev(b)-p['L'][j,0,0])*h*16*(-np.expm1(np.minimum(0,ev(a))))
    score=ev(z)
    for k in range(4):
     active=j>=48 if k>=2 else j<64
     g=f*np.exp((1-2*(k%2))*score-p['V'][j,0]) if active else f
     mat[k]+=g.sum(1)
   W*=mat/len(p['Ar'][l])
   continue
  A=np.minimum""")
exec(s)
exec((root/'research324/test.py').read_text().split('for i in range(8):')[1].join(['for i in range(8):','']))

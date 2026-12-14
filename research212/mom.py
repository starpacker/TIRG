from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research167/joint.py').read_text().replace('3.078e-9','1.669e-9').replace('2.698e-8','2.078e-8').replace('1.891e-8','1.443e-8').replace('.00045609','.00043438').replace('.00006839','.00006812')
s=s.replace('for j in range(64):','sd2=0\nfor j in range(64):')
s=s.replace(' old=up',"""
 if j:
  rho=min(F('.067'),F(1,2*j))
  tau=sqrt(F('.008767')-rho**2+(rho-F('.008767'))/j)*F('.00228')*j/(u*F('.16'))
  sd=min(sd,up((1+eps)*(ss+r*(sqrt(v)+2*gap*tau))))
 sd2+=sd**2
 old=up""")
script=s;exec(script);s=script
print(float(sd2/64))
s=s.replace(' sd=min(sd,up((1+eps)*(ss+r*(sqrt(v)+2*gap*tau))))',""" sd=min(sd,up((1+eps)*(ss+r*(sqrt(v)+2*gap*tau))))
  H2=(F('.008767')+(F('.067')-F('.008767'))/j)*(F('.00228')*j/(u*F('.16')))**2
  var=min(F(L)*H2+F(U) for L,U in zip(['1e-7','1.5e-7','2e-7','3e-7'],['1.679e-8','1.598e-8','1.556e-8','1.515e-8']))
  sd=min(sd,up((1+eps)*((1-u)*sqrt(F('2.078e-8'))+u*sqrt(var))))""")
script=s;exec(script);s=script
print(float(sd2/64))
assert X<F('.052368') and Y<F('.013783') and sd2/64<F('1.949e-8')

from pathlib import Path
here=Path(__file__).resolve().parent
s=(here.parent/'research165/check.py').read_text()
s=s.replace('c=np.log((pi*k)**2)','c=np.log((pi*k)**2/1.71)').replace('return w@','return 1.71*(w@').replace('/45+h@','/45)+h@').replace('50001))**2','50001))**2/1.71')
s=s.replace('def eq(b):','def mass(b):').replace('-mp.cosh(a)','').replace(' b=mp.findroot',' def eq(b):return b*mp.diff(mass,b)/mass(b)-a*mp.tanh(a)\n b=mp.findroot')
s=s.replace('rho=mp.sech(a)**n','rho=mass(b)**(-n)').replace('f**n-mp.cos(a*s)**n','f**n-(mp.cos(a*s)*mass(b)/mp.cosh(a))**n').replace('mp.log(n)/45','1.71*mp.log(n)/45')
exec(s)

from pathlib import Path
source=Path(__file__).with_name('run.py').read_text()
source=source.replace('ifft,freq','ifft,freq,fft').replace(' mean=g2=', ''' P=B+B**3/6+B**2*y/2+B*(y*y+.246)/2
 R=y**3/3+.246*y+P
 pp=ifft(fft(P))
 rr=ifft(fft(R))
 mean=g2=''').replace('  mean+=', '''  r=Y**3/3+p
  local-=d/4*(r*pp+(p-P)*rr)
  g-=d/4*((Y**2+dp)*pp+dp*rr)
  mean+=''' ).replace('avg(p**4)','avg((p-P)**4)').replace('avg((Y**3/3+p)**4)','avg((r-R)**4)').replace("'rows.csv'","'center.csv'")
exec(source)

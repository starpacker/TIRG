from pathlib import Path
s=(Path(__file__).resolve().parents[1]/'research208/orbit.py').read_text()
s=s.replace('   x,w=replace',"""   i1,i2,_=np.where(mask)
   k1=np.where(i1>3,i1-mask.shape[0],i1)
   k2=np.where(i2>3,i2-mask.shape[1],i2)
   assert np.array_equal(1+9*(k1*k1+k2*k2),qv) and np.all(abs(k1)==1)
   target=target*(1j)**((k1*((g>>3)&1)+k2*((g>>4)&1))%4)
   x,w=replace""").replace('[1,2,3,4,5,6,7]','range(8,32)')
exec(s)

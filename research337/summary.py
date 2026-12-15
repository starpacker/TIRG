from pathlib import Path
import numpy as np
folder=Path(__file__).parent
for name in ['1856','556']:
 a=np.load(folder/f'lp{name}.npy')
 print(name,'terms',sum(a[:-1]>1e-8),'sum',sum(a[:-1]),'C',a[-1],'last shift',np.max(np.where(a[:-1]>1e-8)[0])*.05+1.5)

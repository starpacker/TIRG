"""A physical equilibrium with time-odd velocity can trigger a cycle alarm."""
from pathlib import Path
import math,tempfile
import numpy as np
from pack_trap import bitstream,N
from blind import analyze
from sources import digest
def run():
    print('Rayleigh probability',math.exp(-.101**2/.08)-math.exp(-.70**2/.08))
    with tempfile.TemporaryDirectory() as tmp:
        for i,amp in enumerate([.101,.112,.131,.152,.18,.27,.40,.70]):
            theta=np.arange(N)*np.pi/6000+.123*i
            data=amp*np.cos(theta)
            b,c=bitstream(data)
            assert c==0
            f=Path(tmp)/(digest(b)+'.bits')
            f.write_bytes(b)
            r=analyze(f)
            assert r['on'] and r['fft_on'] and r['fft_bin']==500
            assert r['log_e']>=499*math.log(2)-math.log(500)-1e-6
            print(amp,round(r['log_e'],6),r['period'],r['fft_bin'])
if __name__=='__main__':run()

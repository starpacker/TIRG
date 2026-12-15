from pathlib import Path
import subprocess,sys
d=Path(__file__).resolve().parent
for f in ['exterior.py','count.py']:
 subprocess.run([sys.executable,'-B',str(d/f)],check=True)

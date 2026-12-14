import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research210'))
from transmit import *
for s in ['.000021232','.000017473']:
 print(s,improved(s))
report('.000017473','.00207855')

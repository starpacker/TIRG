from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research168/even.py').read_text().split('print(even')[0])
import sys
sys.path.insert(0,str(root/'research163'))
from cert import evalkl
def outcome(u,n):
 for i in n:print(i,even(i,1-R(u)))
 print(evalkl(300,1682,1120,u))
outcome('.003554',[98,100])

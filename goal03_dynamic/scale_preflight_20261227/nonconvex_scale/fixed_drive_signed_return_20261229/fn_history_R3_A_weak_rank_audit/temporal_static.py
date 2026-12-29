from pathlib import Path
from fractions import Fraction as F
import json,contextlib,io
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_A_hidden_q_current/symmetric.py';e={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('out={}')[0],e)
a,b,c=e['a'],e['b'],e['c'];PL=e['PL'];PU=e['PU'];K=e['K'];q=e['q']
KF=[-2*((K(q)-K(a))*P[c]+(K(q)-K(c))*P[a])for P in [PU,PL]]
KG=[-4*(K(q)-K(b))*P[b]for P in [PU,PL]]
r=[KG[1]/KF[0],KG[0]/KF[1]]
print(json.dumps({'K1_F':list(map(float,KF)),'K1_G':list(map(float,KG)),'ratio':list(map(float,r)),'ratio_exact':list(map(str,r))},indent=2))

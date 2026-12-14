from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research166/even.py').read_text()
exec("from mpmath import iv"+s.split('from mpmath import iv')[1].split('p=even')[0])
R=iv.mpf
print(even(98,1-R('.003600')))

from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research297/cost.py').read_text().split('def herm')[0])
for k in [36,40,48,56,64]:
 print(k,(moment(2*k)*(R(32)/14)**k).b)

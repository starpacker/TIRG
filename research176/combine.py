from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research177/cert.py').read_text())
for s in ('.0000335','.0000336','.0000337','.0000338','.0000339','.0000340','.0000341'):
 print(s,loss(s,'159e-9'))

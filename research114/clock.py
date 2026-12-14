from pathlib import Path
root=Path(__file__).resolve().parents[1]
p=(root/'research076/clock.py').read_text()
exec(p.rsplit('exec(s)',1)[0])
exec(s.replace('5.132e-9','4.084e-9').replace('3.799e-8','3.073e-8').replace('2.683e-8','2.205e-8'))

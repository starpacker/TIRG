from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=(root/'research114/clock.py').read_text()
exec(src.replace('3.073e-8','2.698e-8').replace('2.205e-8','1.891e-8').replace('4.084e-9','3.078e-9'))

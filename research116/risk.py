from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research114/risk.py').read_text()
exec(s.replace('.001556','.001451').replace('.037261','.03587').replace('3.073e-8','2.698e-8').replace('.00046562','.00045609').replace('224,226,228,230,232','242,244,246,248,250'))

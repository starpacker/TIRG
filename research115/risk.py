from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research114/risk.py').read_text()
exec(s.replace('.001556','.001493').replace('.037261','.036408').replace('3.073e-8','2.698e-8').replace('224,226,228,230,232','236,238,240,242,244'))

from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research114/risk.py').read_text().split('loss=')[0])
risk(Q('.005014'),[68,70,72,74])
exec((root/'research076/kl.py').read_text().replace('.007810','.005014'))

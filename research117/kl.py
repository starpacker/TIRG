from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research076/kl.py').read_text().replace('.007810','.005619'))

from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research110/cert.py').read_text())

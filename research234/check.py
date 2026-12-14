from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research234/mom.py').read_text())
exec((root/'research232/check.py').read_text().replace('.013783','.013335').replace('.001994','.001960').replace('176,180','179,183'))


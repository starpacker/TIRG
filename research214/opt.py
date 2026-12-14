from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research178/opt.py').read_text().replace('research136','research214').replace('[.00327,.00122853,.003554]','[.00201241,.00055590]')
exec(s)

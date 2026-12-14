from pathlib import Path
here=Path(__file__).resolve().parent
s=(here/'summary.py').read_text()
s=s.replace("exec('def scores():'+s)","""s=s[:s.index('  wide=np.load')]+'''  score=lambda v:np.maximum.accumulate(v,axis=1).mean(1)
  y=score(C)
'''+s[s.index('  s=np.minimum'):]
exec('def scores():'+s)""")
exec(s)

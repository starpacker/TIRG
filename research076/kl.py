from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research074/positive.py').read_text().replace("exec(s[s.index('loss='):]","exec(s[s.index('loss='):].replace('.008143','.007810')")
exec(s)


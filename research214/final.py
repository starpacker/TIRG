from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research178/cert.py').read_text().split("if __name__")[0]
exec(s.replace("research136","research214"))
for args in [('.00201241','2.1175','4.33670',294,'.08823',291),('.00055590','2.6122','4.49368',321,'.09695',315)]:
 bound(*args,n=8192)

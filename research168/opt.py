from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research130/opt.py').read_text().replace('.000322','.000120').replace('.01786','.016990').replace('.055764','.055200').replace('.000061049','.000040614').replace('28e-9','88e-9')
s=s.replace('g,l,c,d,y=v','g,l,c,d,y=v\n if .446>g*2/3 or l>2.521:return 1')
exec(s)

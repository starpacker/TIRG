from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research042/clock.py').read_text().replace("m=F('.000466')","m=F('.00046562')").replace("gap=F('.000067')","gap=F('.00006738')").replace("sqrt(F('3.8e-8'))+u*sqrt(v)","sqrt((1-u/2)*F('3.799e-8')+u/2*F('2.683e-8')-u/2*(1-u/2)*v)+u/2*sqrt(v)").replace("sqrt(Y/12)","sqrt(Y)*F('.266')")
exec(s)

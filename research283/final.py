from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research232/check.py').read_text().replace('.013783','.013262').replace('.001994','.00185556').replace('176,180','190,193')
s=s.replace('u*X','u*R(".051833")').replace('iv.sqrt(X)','iv.sqrt(R(".051833"))')
exec(s.replace('.000017416','.000015206').replace('201e-9','322e-9'))

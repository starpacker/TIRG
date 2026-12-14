from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research236/mom2.py').read_text())
assert X<F('.051833') and Y<F('.013262')
s=(root/'research232/check.py').read_text().replace('.013783','.013262').replace('.001994','.001954').replace('176,180','180,184')
exec(s.replace('u*X','u*R(".051833")').replace('iv.sqrt(X)','iv.sqrt(R(".051833"))'))

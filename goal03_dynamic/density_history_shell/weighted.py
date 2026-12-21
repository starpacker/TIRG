"""Full product, restricting the free vector index to the camera shells.
The orbit polynomial is the orbit average of the observable squared norm."""
from pathlib import Path
import sys,contextlib
dest=Path(__file__).resolve().parent
sys.path.insert(0,str(dest.parent/'density_hodge_product'))
from contract import *
import contract
@contextlib.contextmanager
def patch():
    src=(base/'product.c').read_text(encoding='utf8')
    assert src.count('int k=122-h[i];\n        byte t[7]')==src.count('I m=x*x*size;')==1
    src=src.replace('int k=122-h[i];\n        byte t[7]', '''int k=122-h[i];
        int mag=s[k]-1487;
        int coeff=mag==4500?4:mag==9000?2:mag==22500?1:0;
        if(!coeff)continue;
        byte t[7]''').replace('I m=x*x*size;','I m=x*x*size*coeff;')
    src=src.replace('../density_oct/basis.c',(base.parent/'density_oct'/'basis.c').as_posix())
    with tempfile.TemporaryDirectory(prefix='tirg-hodge-shell-')as td:
        contract.base=Path(td)
        try:
            (contract.base/'product.c').write_bytes(src.encode())
            yield
        finally:contract.base=base
def price(data):
    N={tuple(p):n for b in data['bins']for row in b for p,m,n in row}
    B=[[{tuple(p):F(m,12*n*comb(d,j)*data['scale']**2)for p,m,n in row}for j,row in enumerate(b)]
       for d,b in enumerate(data['bins'])]
    g=[fac(d)*b[0].get(hd.O,F())for d,b in enumerate(B)]
    g2=sum(g);v=four.fourth(B,N)
    sig=F(read('density_mark_center/mass_checked')['sigma'])
    assert v[0]>=g2**2
    u2=g2+sig*ur(sum(v[1:]))
    w=four.transfer(B,four.transfer(B,[ur(x)for x in v]))
    u4=sum(v)+sig*ur(sum(x*x for x in w))
    return dict(energy=[fmt(a)for a in g],var=[fmt(x,29)for x in v],
          mean=fmt(g2),mu2=fmt(u2),mu4=fmt(u4),L2=fmt(ur(u2)),L4=fmt(ur(ur(u4))))
if __name__=='__main__':
    if '--bins'in sys.argv:
        with patch():data=collect()
    else:data=read('density_history_shell/bins')
    v=price(data);print(json.dumps(v,indent=1))
    for k,a in [('bins',data),('checked',v)]:
        p=dest/(k+'.json')
        if '--store'in sys.argv:
            with p.open('x')as f:json.dump(a,f,indent=1);f.write('\n')
        else:assert a==json.loads(p.read_bytes())

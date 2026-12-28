"""Replay exact rational saved proposals for original beta, no optimizer."""
from signed_support_grid import *
p=HERE.parent/'fn_history_original_band/SOURCE_AWARE_FORMS.json';forms=load_forms(p)
d=json.load(open(HERE/'FROZEN_BETA_SUPPORT.json'))
assert d['forms_sha256']==hashlib.sha256(p.read_bytes()).hexdigest()
assert d['source_sha256']==hashlib.sha256(source_path.read_bytes()).hexdigest()
for label in ('rows','lower_rows'):
    for v in d[label]:
        gam=F(v['gamma'])
        w=[F(0),a,gam,b] if label=='rows' else [F(0),-Kbounds(h)[1]/h,-gam,-b]
        Vw=qform(w,V)
        if v['weights'] is None: sup=eps*root_up(Vw)
        else:
            coeff=list(map(F,v['weights']));lam=coeff[7]/w[2]
            assert coeff[0]==1 and coeff[5:]==[lam*x for x in w]
            qi=qform(coeff,forms['C'])
            Q=qform(coeff,forms['A'])+(root_up(qi)+dot(list(map(abs,coeff)),forms['cost']))**2
            u=dmass/Vw
            sup=(-lam+root_up(lam*lam+u*Q/k))/(2*u)
        assert sup==F(v['support_exact'])
        U=dot(w,center)+c+sup
        assert U==F(v['upper_exact']) and (U<0)==v['strict']
assert F(d['best_strict_gamma'])==F('.25') and F(d['lower_strict_abs_gamma'])==F('.6')
print('exact frozen beta replay PASS, beta ∈ (-.6,-.25)')

"""Exact original ungated beta=ell_h/G negative bound; source-aware same 9x9 form, no new physical data."""
from signed_support_grid import *
p=HERE.parent/'fn_history_original_band/SOURCE_AWARE_FORMS.json';forms=load_forms(p)
rr=[]
# Fixed mathematical candidate grid, all reported.
for gam in map(F,('.1','.2','.25','.3','.35','.4','.45','.5')):
    w=[F(0),a,gam,b]
    sup,weights,Q,fee=source_support(forms,w)
    U=dot(w,center)+c+sup
    rr.append(dict(gamma=str(gam),upper=float(U),upper_exact=str(U),strict=U<0,
                   support_exact=str(sup),weights=None if weights is None else list(map(str,weights))))
    print(float(gam),float(U),U<0,flush=True)
best=max((F(x['gamma'])for x in rr if x['strict']),default=F(0))
# Lower ell_h: ell<0, use K_U; S(s)>=S0-C_der s on early switch and >=-cap later.
# Weight mismatch fee uses strict |S0_L|<S0u from old proof, so the same c upper is valid.
aup=Kbounds(h)[1]/h
rl=[]
for gam in map(F,('.4','.5','.6','.7','.8','.9','1')):
    w=[F(0),-aup,-gam,-b]
    sup,weights,Q,fee=source_support(forms,w)
    U=dot(w,center)+c+sup
    rl.append(dict(gamma=str(gam),upper=float(U),upper_exact=str(U),strict=U<0,
                   support_exact=str(sup),weights=None if weights is None else list(map(str,weights))))
    print('lower',float(gam),float(U),U<0,flush=True)
best_lower=min((F(x['gamma'])for x in rl if x['strict']),default=F(2))

# Individual observed static M certificate already in joint price; freeze source-aware beta separately.
out=dict(scope="actual original finite h frozen ungated beta=ell_h/G < -gamma, no gate refit; latent projector coefficient",forms_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),source_sha256=hashlib.sha256(source_path.read_bytes()).hexdigest(),best_strict_gamma=str(best),lower_strict_abs_gamma=str(best_lower),rows=rr,lower_rows=rl)
(HERE/'FROZEN_BETA_SUPPORT.json').write_text(json.dumps(out,indent=2)+'\n')

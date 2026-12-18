"""Replay of the stopped B bridge and the true noisy five-frame lower endpoint."""
from old import *
import paired,mart
def clean():
    bs=baseline.primary()
    assert bs>=rr(raw['bridge']['trial'])-R('1e-40')
    return bs
def price(excess,primary):
    iv.dps=45
    # Only the 28 static columns and the signed integral use this normalization.
    ratio=R('1.273945')/R('1.2929168')
    sigma=sq(ratio)
    tau=sq(sigma)
    m=mart.upper(excess)
    clip=R(4)**4/5**5*R('2.559')**5/8**4*sq(R('.002307456')**2+R('.002315679')**2)
    lead=R('.0026')-ratio*(R('.0026')-primary)
    display('primary, updated, actual clip, static RMS factors',primary,lead,sigma*clip,sigma,tau)
    best=[]
    display('D, t, transfer, same, band, paid, mart, static, normalized, signal, KL')
    for d in old.fees:
        data=forms.charge(same.capped(d,0,0))
        transfer=R(old.transfers[d])/10**9
        cost,t=min((prior.proof(d,data,t),t) for t in prior.times)
        rd=prior.radius(d,data)
        band,paid=prior.band_price(d,rd)
        z=iv.exp(rr(d)/32)
        mv=z*sq(R(56))/16*min((sq(band)*m).b,(sq(band-paid)*m+sq(paid)*old.cross(m)).b)
        st=paired.new(d,rd)
        stop=(lead-sigma*clip-transfer-sigma*cost-tau*mv-sigma*st).a
        signal=(stop-R('1.0784479449e-6'))/250
        second=rr(raw['triple']['second'])
        assert second<R('6.3057152e-6')
        val=(2*signal**2/second).a
        display(d,str(t),transfer,sigma*cost,band,paid,tau*mv,sigma*st,stop,signal,val)
        best.append((val,d,signal.a,stop))
    kl,cap,mu,op=max(best)
    display('best',cap,'stop',op,'mu',mu,'M',second,'I',kl)
    prior.rebase.guard()
    return kl,mu,second,op
if __name__=='__main__':
    assert __debug__
    inp=mart.receipt() if sys.argv[1:]==[] else R(sys.argv[1])
    if sys.argv[1:]:print('SYNTHETIC MOMENT FOR SENSITIVITY ONLY')
    kl,mu,M,op=price(inp+mart.tail(),clean())
    if not sys.argv[1:]:
        assert op>R('.00210909249050')
        assert mu>R('8.43205617026e-6')
        assert M<R('6.3057150505e-6')
        low=R('2.2550835452e-5')
        assert kl>low and 2*R('8.43205617026e-6')**2/R('6.3057150505e-6')>low
        display('drop in W_R with fixed other inputs',2*iv.log(low/R('2.1169334223e-5')))

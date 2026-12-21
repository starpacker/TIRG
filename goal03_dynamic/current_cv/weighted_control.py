"""Sensor weights at the original feedback constants of hodge/sensor.py."""
from control import run,here,fmt,K,F,json

def weights(row):
    p,q,t,lam=(F(row[k]) for k in ('hidden','visible','independent','multiplier'))
    assert p+(q-p)/3<lam and 0<p<q
    def coeff(k):
        m={9:F(1,3),18:F(1,6),45:F(1,12)}.get(k,0)
        return lam**2/(4*(lam-p-(q-p)*m))
    return [coeff(k) for k in K],p,q,t,lam

def upper(row):
    w,p,q,t,lam=weights(row)
    y=run(w)
    assert F(y['gamma_U2'])==F(row['gamma'])
    return dict(hidden=fmt(p,-1),visible=fmt(q,-1),independent=fmt(t,-1),
         multiplier=fmt(lam,-1),trial=y,KL_upper=fmt(t+F(y['upper']),-1))

def main():
    feedback=json.loads((here.parent/'hodge'/'sensor.json').read_bytes())
    return {key:upper(feedback[key]) for key in ('A','B')}
if __name__=='__main__':
    print(json.dumps(main(),indent=2))

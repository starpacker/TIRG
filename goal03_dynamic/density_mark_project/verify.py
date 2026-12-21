"""Check selected and omitted costs and the static overlap from the saved receipts."""
import json,sys,subprocess,math
from pathlib import Path
here=Path(__file__).resolve().parent
def read(x):return json.loads((here/(x+'.json')).read_bytes())
def close(a,b):assert math.isclose(a,b,rel_tol=2e-8,abs_tol=1e-10),(a,b)
def check():
    b=read('cost')
    h=read('move5')
    assert h['rows']==2527154
    old=read('../density_full_drift/check')
    for n in (6,7):
        z=h['gram'][n-6];assert len(z)==3
        close(z[0][0],old[str(n)]['neg2'][4])
        for i in range(3):
            for j in range(3):
                close(z[i][j],z[j][i])
                assert z[i][j]**2<=z[i][i]*z[j][j]+1e-12
        close(sum(sum(row[:2])for row in z[:2]),b['OU']['negative'][n-6]**2)
    direct=read('../density_lag_sum/fees')
    close(h['low']['before'][0],direct['static']['initial'])
    ref=read('../density_insert/energy')
    for k in 'ad':
        c=read('collect_'+k);a=read('emit_'+k);g=read('ninth_'+k)
        assert c['sha256']==a['source']
        pairs=read('../density_insert/pairs_'+k)
        pure=read('../density_insert/pure_'+k)
        sm=read('../density_insert/small_'+k)
        for m in range(6,9):
            d=m-6
            loss=sm['norm'][m] if m==7 else 0.
            for t in range(2):
                E=c['energy'][d][t]
                oldnorm=math.sqrt(sum(r[0]for r in E))
                if not t and m<8:compare=pairs['norm'][m][2]
                else:compare=math.sqrt(sum(y for r,n,u,v,y in pure['bins']if r==t+2 and n==m))
                close(oldnorm,compare)
                tail=sum(r[0]for r in E[17:])
                close(tail,a['tail'][d][t])
                loss+=math.sqrt(tail+a['cost'][d][t])
            close(loss,a['fee'][d])
            close(a['upper'][d],a['signed'][d]+loss)
            assert a['upper'][d]<ref[k][m]
        close(g['old'],ref[k][9]);close(g['upper'],g['signed']+g['fee'])
        assert g['upper']<g['old']
    for t in ('OU','OU_and_partial'):
        close(b[t]['loss']+b[t]['lower'],float(read('../density_exact_end/bounded')['interval'][0]))
    print('Overlap, orbit baselines and all charged tails agree.')
if __name__=='__main__':
    check()
    subprocess.run([sys.executable,'-B','-X','utf8',str(here/'cost.py')],check=True)

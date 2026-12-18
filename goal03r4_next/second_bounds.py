"""Joint posterior interval, including proof-level normalization signs.
No new random draws. The individual scripts check the inequalities at source.
"""
from first_bounds import *
def lower_table():
    s=(base/'a_lower/quote.txt').read_text('utf8').splitlines()[-1]
    assert s.startswith('receipt ')
    a=json.loads(s[8:])['angular']
    mu=F('6.9023329244e-6')
    M=F('.00556094308053')
    assert F(a['mean'])>mu and F(a['M'])<M
    return dict(A=(mu,M,F('2.36')),B=(F('8.43205617026e-6'),F('5.5140327321e-6'),F('.48')))
def lower(t):
    m,s,c=t
    assert 0<m*c<s
    q=m*m/s
    # Partial sum of 2 sqrt(q) atanh(sqrt(q)).
    z=sum(2*q**(k+1)/(2*k+1) for k in range(5))
    return F(int(z*10**19),10**19)
def source():
    x=read(old/'CERTIFICATE.json')
    y=read(base/'joint_fiber/price.json')
    cap=F(read(base/'first_bounds.json')['Dv_upper'])
    assert cap==prices()[0]
    return x,cap,F(y['S_upper']),F(y['components']['fixed_tail'])
def caps(d,S,t,k):
    a=1/(1-iv.exp(-R('1.37')))
    j=R('.00007526458')
    A=R('3.0061')*(rr(d)+R('1.07')*a*rr(S))+R('1.03901')*j
    B=R('3.01')*(rr(d)+R('2.74')*a*rr(S))+R('4.59')*rr(k)+R('1.22')*j+rr(t)
    return dict(A=up(A,15),B=up(B,15))
def assemble(budget,upper,js,k,table):
    channels={}
    for i in 'AB':
        m,s,c=table[i]
        lo=lower(table[i])
        assert lo>F('1.7134575596e-8' if i=='A' else '2.5788592382e-5')
        src=dict(observable_mean_lower=fmt(m),observable_second_upper=fmt(s),clip=fmt(c))
        z=account({i+'_projection':src},i,lo,upper[i],js+(k if i=='B' else 0))
        z['trial']=src
        channels[i]=z
    a,h=map(D,channels['A']['I'])
    b,g=map(D,channels['B']['I'])
    return dict(channels=channels,failure_union_upper=fmt(budget),contrast=audit.contrast(a,b,h,g))
def receipt():
    assert __debug__
    table=lower_table()
    x,d,S,t=source()
    assert 272*7*32*3*8*iv.exp(R(-22))<R('.000409')
    assert iv.exp(-R('7.61'))<R('.0005')
    r=dict(status='INCONCLUSIVE',law='discrete passive startup only',
           hidden_transfer_only=True,confirmation_opened=False)
    for name in ['regular','without_extra_fifth_column']:
        arm=name=='regular'
        q=x['certified_inputs' if arm else 'without_extra_fifth_column_assumption']
        budget=F((x if arm else q)['discrete_failure_union_upper' if arm else 'failure_union_upper'])
        budget+=F('.00045')+F('.000409')+F('.0005')
        k=F(q['B_drive_information_upper'])
        hi=caps(d,S,t,k)
        js=up(rr(d)*(1-iv.exp(-R('1.37'))),15)
        r[name]=assemble(budget,hi,js,k,table)
    return r
def show(r):
    for k in ['regular','without_extra_fifth_column']:
        y=r[k]
        z=y['contrast']
        print(k,y['failure_union_upper'],*[y['channels'][i]['I'] for i in 'AB'])
        print(*(str(z[i])[:16] for i in ['ln_low','ln_high','width','log_A','log_B']))
if __name__=='__main__':
    r=receipt()
    p=base/'second_bounds.json'
    if '--emit' in sys.argv:p.write_bytes((json.dumps(r,indent=2)+'\n').encode())
    else:assert read(p)==r
    show(r)

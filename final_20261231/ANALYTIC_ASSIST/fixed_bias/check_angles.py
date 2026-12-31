"""Exact one-point certificates, including the clipped and reciprocal costs."""
from check_bias import F, bounds, ALO, AHI, C, P1, ceildiv, check

# ref, polynomial coefficients in 1e-4, Riccati lower value
CAP=[
('.234',(34415,-25800,-10310,3445,12464),'-.082'),
('.22',(36353,-28001,-11748,3910,14441),'.026'),
('.2',(38759,-30917,-14071,4609,17924),'.25'),
('.15625',(40711,-35349,-20022,6133,28276),'1.015'),
('.06',(4470,-10461,-10232,2647,21063),'1.86')]
REC=[
('.234',(33780,-24463,-10044,3257,13169),'-.039'),
('.22',(35037,-27311,-11352,3812,15902),'-.010'),
('.2',(36042,-29519,-13167,4399,19008),'.17'),
('.15625',(33561,-31157,-16822,5404,26437),'.70'),
('.06',(3529,-9771,-8964,2475,19995),'1.51')]

def price(row,t):
    ref,p,E=row
    B,H,g0=bounds(F(ref),14,t)
    a,b,c,d,r=(F(x,10000) for x in p)
    check(c<0 and r>0,'coefficient signs')
    v=[B[0],B[1]+b,B[2]+d,B[3]+18*ALO*c]
    e=[x/(1-H[3]) for x in H[:3]]
    gamma=(v[2]+v[3]*e[2])/(1-C+162*e[2])
    check(gamma>0 and v[3]-162*gamma*H[3]<0,'dual signs')
    vm=max(0,a+18*t*c+gamma*18*AHI*g0)
    c0=v[0]+gamma*24*P1+(v[3]-162*gamma)*e[0]+F(3,4)*vm
    c1=v[1]+gamma*18*t+(v[3]-162*gamma)*e[1]+vm/3
    z=max(0,c1/(2*gamma*C))
    return (F(E)-c0-c1*z+gamma*C*z*z)/r-t*300/37


def riccati(p, energy, lam, L=4096):
    # Integer F_i = D*f(i/L).  2 f' + P - f^2 >= energy everywhere.
    # Quadratic interpolation error of P below its chord <= H/(8 L^2).
    D = 10**14
    a,b,c,d,r=p
    ext=d*512-abs(c)*64-abs(b)*8-abs(a)
    check(ext>0 and 8*ext>10000*energy,'exterior')
    H=2*abs(b)+48*abs(c)+768*d+4*r
    den=10000*L**4
    def required(i):
        P=i*(a*L**3+i*(b*L**2+i*(c*L+i*d)))
        if lam==9:
            P+=r*min(i*i,9*L**2)*L**2
            num,bot=0,1
        else:
            bot=i*i+(lam-2)*L**2
            num=r*((lam+2)*bot-lam**2*L**2)*L**4
        return ceildiv(((int(energy*10000)*L**4-P+H*L**2//8)*bot-num)*D**2,den*bot)
    check(H*L**2%8==0 and (energy*10000).denominator==1,'integer input')
    f=0
    prev=required(-8*L)
    for i in range(1-8*L,8*L+1):
        nxt=required(i)
        # Trial next value, then check both endpoint inequalities exactly.
        g=f+ceildiv(f*f+prev,2*D*L)
        for _ in range(10):
            deficit=g*g+nxt-2*D*L*(g-f)
            if deficit<=0:
                break
            g+=ceildiv(deficit,2*D*(L-64))
        check(2*D*L*(g-f)>=max(f*f+prev,g*g+nxt), 'Riccati integer certificate')
        f,prev=g,nxt
        check(abs(f)<=64*D,'Riccati size')
    check(f<=0,'right jump sign')

def main():
    for name,rows in (('cap',CAP),('reciprocal',REC)):
        low=0
        for row,high in zip(reversed(rows),[70,160,200,225,234],strict=True):
            ref,p,E=row
            lam=9 if name=='cap' else (24 if ref=='.234' else 16)
            riccati(p,F(E),lam)
            gap=min(price(row,F(t,1000)) for t in (low,high))
            target=F('.35') if lam==9 else lam*F('.0072')
            print(name,low,high,'/1000, lambda',lam,'minimum surplus x1e-6 (floor)',int(10**6*gap))
            check(gap>target,'angular certificate')
            if ref=='.234':
                check(price(row,F(ref))> (F('.42') if lam==9 else F('.236')),'deep endpoint')
            low=high
        check(low==234,'closed mass window')
    check((9-6*F('.0972')/F('.065'))*F('.935')*300/37>F('.065')*(F('.42')+F('.29')),'space reserve')
    print('PASS: TV and reciprocal certificates on full mass window.')

if __name__=='__main__':
    main()

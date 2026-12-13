from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research054/interval.py').read_text().split("z=R('3.4')")[0]
s=s.replace('def H(lo,hi):','def H(lo,hi,m=1):').replace("y=z-R('.35')","y=z+R('.25')").replace('while not low(y)>r:', 'while not 2*low(y)>m*r:').replace('return up(v)','return up(v)+up(y+iv.sqrt(2*hi))')
s=s.replace('total=R(0)','total=R(0);front=R(0)').replace('total+=h*H(a+k*h,a+(k+1)*h)','front+=h*H(a+k*h,a+(k+1)*h);total+=h*sum(H(a+k*h,a+(k+1)*h,m) for m in (1,2))')
s=s.replace("l=R('.41')","l=R('.425')")
exec(s)
print(p,total,front)
s=(root/'research055/kl.py').read_text()
exec(s[s.index('loss='):].replace('3*total','total').replace('2*p*(total','p/2*(front').replace('N=512','N=1024').replace('(23,24,25,26)','(19,20,21,22,23)'))

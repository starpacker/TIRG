from mpmath import iv
iv.dps=35
R=iv.mpf
for l,c,U,H,x,y,p in [(35,372,3647,29039,324,218,310),(45,373,3833,31374,328,224,375),(55,403,4020,33914,330,226,420)]:
 T=25*l
 c=R(c)/1000
 assert c*32<R('3.76')**2
 V=c*(iv.sqrt(x)+iv.sqrt(y))**2
 M=T-V-2*p*iv.sqrt(c*9/64)
 assert M>0
 tail=(R('3.76')*x+122)**2*(iv.exp(R('51.964')-R('.2')*x)+iv.exp(61*iv.log(R(y)/122)-R(y-122)/2))
 exc=V/(T-V)*8*32*H*p**2/(p**2-U)**2
 ans=(U+tail+4*H/M+exc)*16/2500000
 print(l,M,tail,exc,ans)
 if l==35:assert ans<R('.026087')

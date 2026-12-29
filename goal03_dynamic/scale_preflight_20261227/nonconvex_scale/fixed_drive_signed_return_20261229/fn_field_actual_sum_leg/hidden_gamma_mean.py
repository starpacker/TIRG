from pathlib import Path
p=Path(__file__).resolve().parent.parent/'tirg_actual_B_R3_direct_source_certificate'/'certify.py'
exec(p.read_text().split('terms=[]')[0])
pair={(1,1,0):F(1,2),(1,0,1):F(1,2),(0,1,1):F(1,2)}
z2={(1,1,1):F(1)}
terms=[]
for (i,j),c in alpha.items():
 xi=powp(X,i); eta=powp(I,j)
 terms.append((mul(pair,mul(xi,eta)),F(3,2)+i+3*j,j,c))
 terms.append((mul(z2,mul(xi,eta)),F(5,2)+i+3*j,j,c*(-F(21,2)-7*i-21*j)/F(2*j+2)))
 if i:terms.append((mul(z2,mul(powp(X,i-1),eta)),F(5,2)+i-1+3*j,j,c*F(i,2)/F(2*j+2)))
mean=(zero,zero);ms=[(zero,zero)]*3
for poly,den,j,c in terms:
 mean=add(mean,scale(angular(poly,den,j),c))
 for k in range(3):ms[k]=add(ms[k],scale(angular(mul(poly,{tuple(int(i==k) for i in range(3)):one}),den,j),c))
mean=times(mean,scale(sqrtpi,F(15,16)));ms=[times(v,scale(sqrtpi,F(105,32))) for v in ms]
hidden=scale(mean,-2*F('.824'));hms=[scale(v,-2*F('.824')) for v in ms]
cert=json.loads((p.parent/'CERTIFICATE.json').read_text())['rigorous_interval_rational_outward']
meanG=tuple(map(F,cert['mean']));msG=[tuple(map(F,v)) for v in cert['cross']]
combined=add(scale(meanG,F('.36')),hidden)
combined_ms=[add(scale(v,F('.36')),h) for v,h in zip(msG,hms)]
coeffs=[scale(add(v,scale(combined,-1/a)),a*a) for v,a in zip(combined_ms,l)]
lo=[F('.083712')-1/l[0],F('.047734')-1/l[1],F('.020851')-1/l[2]]
hi=[F('.083830')-1/l[0],F('.047763')-1/l[1],F('.020855')-1/l[2]]
projected=combined
for c,a,b in zip(coeffs,lo,hi):projected=add(projected,times(c,(a,b)))
def outward(x,n=15):
 q=10**n;return [str(F(x[0].numerator*q//x[0].denominator,q)),str(F(-((-x[1].numerator*q)//x[1].denominator),q))]
print(json.dumps({'scope':'analytic Gaussian comparator projection, not actual rho sign','Gamma_Z_f':outward(mean),'Gamma_Z_f_display':[float(v) for v in mean],'hidden_correction_mean_gamma':outward(hidden),'hidden_display':[float(v) for v in hidden],'combined_gamma_mean':outward(combined),'combined_gamma_mean_display':[float(v) for v in combined],'combined_reference_projection_coefficients':[outward(v) for v in coeffs],'combined_projected_actual_power_interval':outward(projected),'combined_projected_actual_power_display':[float(v) for v in projected]},indent=2))

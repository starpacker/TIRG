from pathlib import Path
f=Path('integrate.cpp')
txt=f.read_text();s=txt.index('  for(int mask=');e=txt.index('  I X[',s)
f.write_text(txt[:s]+'''  auto coeff=[](Poly g,I*p){
   p[0]=I(1);
   for(int i=1;i<=N;i++){
    I v;
    for(int j=1;j<=min(i,6);j++)v=v+g[j]*p[i-j]*D(j);
    p[i]=v/D(i);
   }
  };
  I p[N+1];
  coeff(a,p);
  for(int j=0;j<k;j++){
   I q[N+1]; coeff(reject[j],q); I u=expon(reject[j][0]);
   for(int i=0;i<=N;i++)q[i]=-q[i]*u;
   q[0]=I(1)+q[0];
   for(int i=N;i>=0;i--){
    I v;
    for(int m=0;m<=i;m++)v=v+p[i-m]*q[m];
    p[i]=v;
   }
  }
  I z=expon(a[0])*(2*w);
  D err=0x1p-81L*(1<<k);
  for(int j=0;j<=KMAX;j++){
   I v;
   for(int i=j%2;i<=N;i+=2)v=v+p[i]/D(i+j+1);
   sums[j]=(v+I(err,err))*z;
  }
''' +txt[e:])

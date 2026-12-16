"""Generate a four-lane version of the independent scalar reference."""
from pathlib import Path
root=Path(__file__).resolve().parent
s=(root/'weakline.cpp').read_text(encoding='utf-8-sig')
s=s.replace('struct C {\n double r,i;','typedef double V __attribute__((vector_size(32),aligned(8)));\nstruct C {\n V r,i;')
s=s.replace('inline double abs2','inline V abs2')
s=s.replace('double ell=0,ux=0,dm=0,ws=0;', 'V ell={},ux={},dm={},ws={};')
s=s.replace('double *values,double *meta,Space', 'V *values,V *meta,Space')
a=s.index(' double gate=ell')
b=s.index(' REP(i,M){',a)
s=s[:a]+"""
 V gate={},active={};
 REP(i,4){
  active[i]=ell[i]<0;
  gate[i]=exp(ell[i]<0?ell[i]:0.);
  meta[0][i]=exp(ws[i]-ux[i]);meta[1][i]=sqrt(dm[i]);meta[2][i]=ell[i];
 }
 for(int k=3;k<7;++k)meta[k]=V{};
"""+s[b:]
s=s.replace('meta[k]=sqrt(meta[k]);','REP(l,4)meta[k][l]=sqrt(meta[k][l]);')
s=s.replace('REP(i,7)meta[7+i]=sqrt(abs2(ellv.c[i]));','REP(i,7){V u=abs2(ellv.c[i]);REP(l,4)meta[7+i][l]=sqrt(u[l]);}')
s=s.replace('(ell<0?r0.c[0].r:0)','active*r0.c[0].r').replace('(ell<0?r1.c[0].r:0)','active*r1.c[0].r')
s=s.replace('double*values,double*meta){','V*values,V*meta){')
(root/'lanes.cpp').write_text(s,encoding='utf8')

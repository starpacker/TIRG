from pathlib import Path
p=Path('box.cpp').read_text()
i=p.index('   for(int i=0;i<n;i++)if(k')
j=p.index('  Z e[n];',i)
p=p[:i]+'''   for(int i=0;i<n;i++){
     int b=12+((j-48)/4*n+i)*4;
     out[b]=x.x[i].x.n; out[b+1]=x.x[i].x.h;
     out[b+2]=x.x[i].y.n; out[b+3]=x.x[i].y.h;
   }
  }
'''+p[j:]
Path('all.cpp').write_text(p)
Path('allbox.py').write_text(Path('boxes.py').read_text().replace('box.so','all.so').replace('zeros(72)','zeros(2472)'))
q=Path('extract.py').read_text().replace('from boxes','from allbox').replace('raw.jsonl','all.jsonl').replace('if step%12 not in (2,5,6,9) or tag in seen: continue','if (step%12 not in (2,5,6,9) and step!=0) or tag in seen: continue')
q=q.replace('  def item(p):','  def item(p):').replace('   box=boxes(d.pack(p,[i]))[0]', '''   code=key(*p[:3],i)
   if code not in memory:memory[code]=boxes(d.pack(p,[i]))[0]
   box=memory[code]''').replace('seen=set()','memory={};seen=set()')
Path('extract_all.py').write_text(q)

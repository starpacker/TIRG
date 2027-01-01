"""Draw the complete continuous-film holdout. No jitter or subsampling."""
import csv
from pathlib import Path
P=Path(__file__).resolve().parent
rows=list(csv.DictReader((P/'movie_labels.csv').open()))
assert len(rows)==32
rows.sort(key=lambda r:(r['group'],-int(r['T']),int(r['id'])))
ink='#142f41'
muted='#536776'
forward='#007f78'
reverse='#ba4728'
grid='#d5e0e2'
gray='#77868f'
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="973" viewBox="0 0 1160 973">',
     '<title>九站环的三十二部连续录像</title>',
     '<rect width="1160" height="973" fill="#fff"/>',
     '<g font-family="Noto Sans CJK SC,Microsoft Yahei,sans-serif">']
add=svg.append
def txt(x,y,s,size=15,color=ink,bold=400,anchor="start"):
    add(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{bold}" text-anchor="{anchor}">{s}</text>')
def line(x,y,z,w,c=grid,d=1):
    add(f'<path d="M{x:.2f} {y:.2f} L{z:.2f} {w:.2f}" stroke="{c}" stroke-width="{d}"/>')
def dot(x,y,c):
    add(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5.3" fill="{c}"/>')

txt(40,40,'TIRG    /    旋转四次势场    /    连续录像检验',15,muted,600)
txt(40,86,'同一批读数，补回一位标定后能看出时间方向',31,ink,700)
txt(40,120,'每行一部录像，含 12 万对相关读数。颜色表示揭盲后的真实播放方向。',17,muted)
for x,c,s in [(775,forward,'正放'),(872,reverse,'倒放'),(969,gray,'平衡对照')]:
    dot(x,114,c)
    txt(x+13,120,s,16)
line(40,144,1120,144,ink,1.5)
for x,s in [(40,'组'),(98,'片号'),(183,'未标定的旋转参数'),(519,'标定后的旋转参数'),(848,'每站熵产生率')]:
    txt(x,181,s,18,ink,700)
for left in (183,519):
    for v in (-1,0,1):
        x=left+136+v*110
        txt(x,210,str(v).replace('-','−'),14,muted,500,'middle')
for v in (0,3,6,9):
    txt(848+28*v,210,str(v),14,muted,500,'middle')
for j,key in enumerate("ABCD"):
    y=224+164*j
    if j%2==0:
        add(f'<rect x="36" y="{y}" width="1084" height="156" fill="#f2f6f6"/>')
    txt(50,y+85,key,21,ink,700)
    for v in (0,3,6,9):
        line(848+28*v,y+4,848+28*v,y+152,grid)
    target=float(rows[8*j]['target'])
    line(848+28*target,y+4,848+28*target,y+152,ink,2)
    for left in (183,519):
        for v in (-1,0,1):
            x=left+136+v*110
            line(x,y+4,x,y+152,gray if v==0 else grid,1.1)
    for k in range(8):
        r=rows[8*j+k]
        assert r['group']==key
        c=gray if key=='D' else (forward if int(r['T'])==1 else reverse)
        h=y+12+19*k
        txt(133,h+4,str(r['id']).zfill(2),13,muted,400,'end')
        s=float(r['signed_b'])
        for center,value in ((319,s*int(r['S'])),(655,s)):
            line(center,h,center+110*value,h,c,1.6)
            dot(center+110*value,h,c)
        est=float(r['new'])
        line(848+28*target,h,848+28*est,h,c,1.6)
        dot(848+28*est,h,c)
line(40,886,1120,886,ink,1.5)
txt(40,920,'前两列取复比值的虚部。右列圆点为估计值，深色竖线为独立平衡求积给出的真值。',16,ink)
txt(40,948,'A、B、C 为三组有驱动参数，D 为零驱动。判别结果按录像计，标定前后耗散估计相同。',15,muted)
add('</g></svg>')
(P/'movie.svg').write_text('\n'.join(svg)+'\n',encoding='utf-8')

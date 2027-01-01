"""Draw frozen predictions only. Scores are the independently audited fixed weights."""
from pathlib import Path
import sys,json,math
from html import escape

def draw(out):
    rows=json.loads((out/'nord.json').read_text())
    scan=json.loads((out/'adaptive.json').read_text())
    a,c,b=rows['records'][0]['example']['best']['T_counts']
    n=a+b+c
    p=(c+2*b)/(2*n)
    ink='#142e46'
    muted='#475f74'
    green='#00756F'
    orange='#B9401E'
    blue='#65829B'
    pale='#DFE8ED'
    buf=['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="800" viewBox="0 0 1120 800">',
         '<title>一比特观测与隐平衡假设</title>',
         '<g font-family="Noto Sans CJK SC,PingFang SC,Microsoft YaHei,sans-serif">']
    add=buf.append
    def label(x,y,t,size=15,color=ink,weight=400,anchor='start'):
        add(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}">{escape(str(t))}</text>')
    def line(x,y,z,w,color=pale,width=1,dash='none'):
        add(f'<path d="M{x:.2f} {y:.2f}L{z:.2f} {w:.2f}" stroke="{color}" stroke-width="{width}" stroke-dasharray="{dash}"/>')
    def dot(x,y,r,col):
        add(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{col}" stroke="white" stroke-width="1.2"/>')
    add('<rect width="1120" height="800" fill="white"/>')
    label(47,37,'TIRG   /   细菌鞭毛马达   /   冻结 04',15,green,700)
    label(45,82,'一比特记录能排除哪些平衡解释？',33,ink,700)
    label(46,116,'五条完整记录均未过线，整段预测失败。下图展示两条长记录的预设十秒分窗检验。',18,muted)
    line(46,136,1074,136)
    label(46,172,'A     七个阳性窗口均来自 20 号马达',21,ink,700)
    label(46,202,'每个点对应一个十秒窗口，纵轴为三帧与曝光复核中较小的对数证据。',15,muted)
    for j,v in enumerate((20,29)):
        dot(835+j*110,193,6,[green,blue][j])
        label(850+j*110,199,str(v)+' 号')
    def x(t):return 103+920*t/340
    def y(v):return 226+209*(70-v)/180
    for v in [-100,-50,0,50]:
        label(87,y(v)+5,v,14,muted,400,'end')
        line(103,y(v),1023,y(v),pale if v else '#90a5b2')
    for t in range(0,341,40):
        line(x(t),436,x(t),442,muted)
        label(x(t),462,t,14,muted,400,'middle')
    label(1044,462,'秒',14,muted)
    cut=rows['cut']
    line(103,y(cut),1023,y(cut),orange,1.6,'7 5')
    label(1030,y(cut)+5,f'{cut:.2f}',14,orange,700)
    label(1030,y(cut)-14,'阈值',13,orange)
    for j,k in enumerate(('29','20')):
        col=[blue,green][j]
        pts=[(v['t'],v['original']['L']) for v in scan[k]['blocks']]
        hits=[(r[1]/1e4,r[3]) for r in rows['records'][1-j]['hits']]
        assert [t for t,l in pts if l>=cut]==[t for t,l in hits]
        assert all(abs(dict(pts)[t]-l)<1e-8 for t,l in hits)
        for (i,a0),(h,b0) in zip(pts,pts[1:]):
            line(x(i+5),y(a0),x(h+5),y(b0),col,1.9)
        for i,v in pts:dot(x(i+5),y(v),6 if v>=cut else 4,orange if v>=cut else col)
    label(x(222),399,'29 号仅有 23 个完整窗口',14,blue)
    line(46,485,1074,485)
    label(46,523,'B    放大 20 号的 330–340 秒',20,ink,700)
    label(46,553,'将每帧位置编码为亮或暗。',15,muted)
    cx,cy,R=138,642,72
    dot(cx,cy,R,pale)
    def arc(q):return f'{cx+R*math.cos(math.tau*q):.3f} {cy+R*math.sin(math.tau*q):.3f}'
    for u in (0,.14,.28,.42):
        add(f'<path fill="{green}" d="M{cx} {cy}L{arc(u)}A{R} {R} 0 0 1 {arc(u+.1)}Z"/>')
    dot(cx,cy,6,'white')
    label(234,600,'同一个平衡模型',16,ink,700)
    label(234,628,'能同时拟合两张配对表',16)
    label(234,659,'6.3 ms 和 12.6 ms',17,green,700)
    label(234,685,'最大 TV 误差 0.000733',15,muted)
    label(234,711,'绿色扇区记为亮',14,green)
    line(502,510,502,721)
    label(539,523,'C    中心为亮时，两侧都暗的比例',20,ink,700)
    label(539,553,f'共 {n:,} 个亮中心。下限用实测单侧频率代入。',15,muted)
    for i,(v,lab,col) in enumerate(((p*p,'平衡下限',blue),(b/n,'实测频率',orange))):
        yt=590+57*i
        label(539,yt+19,lab,16)
        end=643+279*v/.125
        line(643,yt+11,end,yt+11,col,25)
        label(end+13,yt+19,f'{100*v:.2f}%',18,col,700)
    label(539,710,f'双暗出现 {b} 次。该窗口的较弱对数证据为 63.24。',15,muted)
    line(46,733,1074,733)
    label(46,759,'前提为平稳、全偶隐状态与相应的无记忆读出。不能据此认定真实马达稳态或估计 ATP 消耗。',14,muted)
    label(46,783,'数据源   Nord et al.   Nature Communications (2022)   ·   DOI 10.1038/s41467-022-30295-7   ·   归档键 20、29',13,muted)
    add('</g></svg>')
    (out/'motor.svg').write_text('\n'.join(buf)+'\n',encoding='utf-8')

if __name__=='__main__':
    draw(Path(sys.argv[1] if len(sys.argv)>1 else 'out'))

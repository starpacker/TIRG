"""Regenerate a diagram directly from the archived blind counts (rounds 06-09)."""
import json
from pathlib import Path
from html import escape
def load(f):return json.loads(Path(f+'.json').read_text())
teal='#00746D'
ink='#132F43'
gray='#506779'
blue='#3C6699'
red='#AC471B'
light='#E7EDF0'
S=['<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="930" viewBox="0 0 1200 930">',
   '<title>留盲检验 06–09 结果，实际观测和理论预测</title>',
   '<rect width="1200" height="930" fill="#fff"/>',
   '<g font-family="Noto Sans CJK SC, PingFang SC, Microsoft YaHei, sans-serif">']
def t(x,y,s,size=17,c=ink,w=400,anchor='start'):
    S.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{c}" font-weight="{w}" text-anchor="{anchor}">{escape(s)}</text>')
def line(a,b,x,y,c=light,w=1,dash='none'):
    S.append(f'<path d="M{a},{b} L{x},{y}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{dash}"/>')
def bar(x,y,w,h,c):
    S.append(f'<rect x="{x}" y="{y}" width="{w:.3f}" height="{h}" fill="{c}" rx="2"/>')
def dot(x,y,c,open=False):
    S.append(f'<circle cx="{x:.3f}" cy="{y}" r="6" fill="{"white" if open else c}" stroke="{c}" stroke-width="2.5"/>')
def title(x,y,l,s):
    t(x,y,l,21,teal,700)
    t(x+36,y,s,21,ink,700)
def panel(x,y,s):t(x,y,s,15,gray)

t(46,40,'TIRG     /     公开实验     06 – 09',16,teal,700)
t(45,86,'一比特观测能排除哪些物理解释？',34,ink,700)
t(46,120,'A、B 检验指定的隐平衡模型。C 用匿名位置位串识别调制。D 另用位置次序核对动力学变化。',18,gray)
line(46,146,1154,146,ink,1.5)
line(600,172,600,809)
line(46,488,1154,488)
title(46,191,'A','细菌马达  ·  同三个时刻')
panel(46,224,'当中间一帧亮时，前后两帧同时暗的频率')
w=load('movie_audit')['words']
n=sum(w[2:4]+w[6:])
assert n==131563
a=w[2]/n*100
b=((w[2]+w[3])/n)**2*100
for y,k,val,c in [(271,'实测',a,teal),(326,'平衡约束代入值',b,blue)]:
    t(46,y+5,k,16)
    bar(189,y-10,275,20,light)
    bar(189,y-10,275*val/7,20,c)
    t(556,y+6,f'{val:.4f}%',17,c,700,'end')
t(46,381,'共同平衡模型对三张两帧表的拟合误差为零。',16,ink,500)
t(46,413,'完整三帧的最小总变差距离为 4.8188%。',16,ink,500)
panel(46,451,'320,398 个重叠三帧。经验距离不等于总体下界。')

r=load('ring')
title(638,191,'B','环形光阱  ·  跨体系迁移')
panel(638,224,'39 列共同计算，原方法与新方法使用相同的搜索范围')
for y,label,val,c in [(271,'固定翻转率',r['legacy'],gray),(326,'积分检验',r['score'],teal)]:
    t(638,y+5,label,16)
    bar(759,y-10,292,20,light)
    bar(759,y-10,val/110*292,20,c)
    t(1152,y+6,f'{val:.2f}',18,c,700,'end')
x=759+r['cut']/110*292
line(x,245,x,347,red,2,'4 3')
t(x,368,'门槛 14.06',15,red,600,'middle')
t(638,407,'修订后的检验越线，原权重未越线。',17,ink,500)
panel(638,451,'数值为较弱项的自然对数证据。检验有平稳与读出前提。')

title(46,535,'C','光阱开关  ·  两批 126 条记录')
panel(46,570,'判对静态或同时命中驱动与频率，容差 1%')
for x,s,c in [(171,'镜像周期法',teal),(345,'频谱基准',blue)]:
    bar(x,596,17,11,c)
    t(x+26,607,s,15,c,500)
rows=sum([load(p+'_outcome')['results'] for p in ['first','repeat']],[])
for y,amp,name in [(650,0,'静态'),(714,10,'强驱动'),(778,1,'弱驱动')]:
    records=[q for q in rows if q['amp']==amp]
    t(46,y+6,name,17)
    for delta,key,c in [(-10,'',teal),(10,'fft_',blue)]:
        num=sum((v[key+'hit'] if amp else not v[key+'predicted']) for v in records)
        bar(171,y+delta-6,280,12,light)
        bar(171,y+delta-6,280*num/len(records),12,c)
        t(547,y+delta+5,f'{num} / {len(records)}',15,c,700,'end')
title(638,535,'D','不依赖增益的三帧位置次序')
panel(638,570,'第二批，中心位置为极值的概率增量（百分点）')
for x,s,c,o in [(757,'实测',teal,False),(904,'理论预言',blue,True)]:
    dot(x,603,c,o)
    t(x+16,608,s,15,c,500)
z=load('repeat_ordinal')['summary']
for y,amp,label in [(658,'10','强调制'),(738,'1','弱调制')]:
    t(638,y+5,label,17)
    line(746,y,1136,y)
    for k,c,o in [('mean_diff',teal,False),('forecast',blue,True)]:
        num=100*z[amp][k]
        x=746+30*num
        dot(x,y,c,o)
        t(x,y+(29 if o else -14),f'{num:.2f}',16,c,600,'middle')
for i in (0,4,8,12):
    t(746+i*30,802,str(i),14,gray,400,'middle')
line(746,780,1136,780,gray)
line(46,836,1154,836,ink,1.5)
t(46,873,'解释范围',17,ink,700)
t(150,873,'A、B 为已知实验类型的结果留盲。C 在提交预测后核对激光通道。D 使用该通道分段。',16,gray)
t(150,903,'文件不等于独立微球。含未约束慢惯性的平衡振子也能触发周期报警。',16,gray)
S.extend(['</g>','</svg>'])
Path('overview.svg').write_text('\n'.join(S)+'\n')

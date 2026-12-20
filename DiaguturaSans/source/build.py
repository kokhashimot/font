"""Diagutura Sans Light の字形生成。元の1.000を読み、大文字8字の描き直しと小文字・数字・記号の追加を行う。
通常は make.py から呼ぶ。単体では python build.py in.otf out.otf"""
import sys, math
from fontTools.ttLib import TTFont
from fontTools.pens.recordingPen import RecordingPen
from fontTools.pens.pointPen import SegmentToPointPen
from fontTools.pens.t2CharStringPen import T2CharStringPen
from fontTools.pens.boundsPen import BoundsPen
from fontTools.feaLib.builder import addOpenTypeFeaturesFromString
from booleanOperations.booleanGlyph import BooleanGlyph

H=35            # 線幅70の半分
X,ASC,DSC,OV=460,780,-200,9   # Futura寄り: xハイトを低く、アセンダーを大文字より高く
# 斜めの線が尖って基準線に触れる角は、丸(OV)より大きくはみ出させる。面積が小さく、そのままでは浮いて見えるため
PT=14   # 元の大文字 N M V W の尖った角(13〜14)に合わせる
SL=0.306        # D/E/F/G/H の内側の横画と同じ右下がりの勾配
TH=math.atan(SL); SEC=math.sqrt(1+SL*SL)
d2r=math.radians
k=math.tan

def off(seg,s):
    """segをs(進行方向左が+)だけオフセットし [start,(curve...)]"""
    if seg[0]=='L':
        (x0,y0),(x1,y1)=seg[1:3];l=math.hypot(x1-x0,y1-y0)
        nx,ny=-(y1-y0)/l*s,(x1-x0)/l*s
        return (x0+nx,y0+ny),[('l',(x1+nx,y1+ny))]
    _,(cx,cy),r,a0,a1=seg
    sg=1 if a1>a0 else -1; R=r-sg*s
    # 極点で分割
    cuts=[a0]+sorted([q for q in range(-720,721,90) if min(a0,a1)+.5<q<max(a0,a1)-.5],reverse=sg<0)+[a1]
    P=lambda a:(cx+R*math.cos(d2r(a)),cy+R*math.sin(d2r(a)))
    out=[]
    for a,b in zip(cuts,cuts[1:]):
        h=4/3*k(d2r(b-a)/4)*R;p,q=P(a),P(b)
        out.append(('c',(p[0]-h*math.sin(d2r(a)),p[1]+h*math.cos(d2r(a))),(q[0]+h*math.sin(d2r(b)),q[1]-h*math.cos(d2r(b))),q))
    return P(a0),out

def contour(start,ops): return (start,ops)
def poly(*pts): return contour(pts[0],[('l',p) for p in pts[1:]])
def rect(x0,y0,x1,y1): return poly((x0,y0),(x1,y0),(x1,y1),(x0,y1))
def stroke(*segs,h=H):
    segs=[s for s in segs if s[0]=='A' or math.dist(s[1],s[2])>.01]
    L=[off(s,h) for s in segs]; R=[off(s,-h) for s in segs]
    ops=[]
    for i,(p,o) in enumerate(R):
        if i and math.dist(p,last)>.01: ops.append(('l',p))
        ops+=o; last=o[-1][-1]
    ops.append(('l',L[-1][1][-1][-1]))
    for i in range(len(L)-1,-1,-1):
        p,o=L[i]; st=[p]+[q[-1] for q in o]
        if i<len(L)-1 and math.dist(st[-1],L[i+1][0])>.01: ops.append(('l',st[-1]))
        for j in range(len(o)-1,-1,-1):
            ops.append(('l',st[j]) if o[j][0]=='l' else ('c',o[j][2],o[j][1],st[j]))
    return contour(R[0][0],ops[:-1] if math.dist(ops[-1][-1],R[0][0])<.01 and ops[-1][0]=='l' else ops)
def ring(x0,y0,x1,y1):
    def st(x0,y0,x1,y1,rev):
        r=(x1-x0)/2;cx=x0+r;K=.5523*r
        o=[('c',(x1,y0+r-K),(cx+K,y0),(cx,y0))];pts=None
        c=[('l',(x1,y0+r)),('c',(x1,y0+r-K),(cx+K,y0),(cx,y0)),('c',(cx-K,y0),(x0,y0+r-K),(x0,y0+r)),('l',(x0,y1-r)),('c',(x0,y1-r+K),(cx-K,y1),(cx,y1)),('c',(cx+K,y1),(x1,y1-r+K),(x1,y1-r))]
        return (x1,y1-r),c
    s,c=st(x0,y0,x1,y1,0); s2,c2=st(x0+70,y0+70,x1-70,y1-70,0)
    # 内側は逆回り
    P=[s2]+[o[-1] for o in c2];rv=[('l',P[i]) if c2[i][0]=='l' else ('c',c2[i][2],c2[i][1],P[i]) for i in range(len(c2)-1,-1,-1)]
    return [(s,c),(s2,rv)]
def mp(cs,f): return [(f(c[0]),[(o[0],*[f(p) for p in o[1:]]) for o in c[1]],*c[2:]) for c in cs]
def shift(cs,dx,dy=0): return mp(cs,lambda p:(p[0]+dx,p[1]+dy))
def rot(cs,w,h=X): return mp(cs,lambda p:(w-p[0],h-p[1]))
def band(x0,x1,ytop):   # 右下がりの帯。両端は垂直切り。ytop=x0での上端
    t=70*SEC;d=(x1-x0)*SL
    return poly((x0,ytop),(x0,ytop-t),(x1,ytop-d-t),(x1,ytop-d))
def bar(x0,x1,ytop):    # 右端をE/Fと同じく直角に切る
    t=70*SEC
    e=(x1,ytop-(x1-x0)*SL); ux,uy=math.sin(TH),math.cos(TH)
    return poly((x0,ytop),(x0,ytop-t),(e[0]-70*ux,e[1]-70*uy),e)

def arch(w,r,top=None,ybot=0):
    """Dの肩: ステム頭から右下がりの直線→真円→右ステム"""
    X=top or globals()['X']
    xc=w-H-r; yl=lambda x:X-H*SEC-SL*x
    yc=yl(xc)-r*SEC
    tx,ty=xc+r*math.sin(TH),yc+r*math.cos(TH)
    a=90-math.degrees(TH)
    segs=[('A',(xc,yc),r,a,0)]
    ux,uy=H*math.sin(TH),H*math.cos(TH)   # 直線の右端は円弧の始点と同じ向きに切る
    head=poly((0,X),(0,X-70*SEC),(tx-ux,ty-uy),(tx+ux,ty+uy))
    return [head,stroke(*segs,('L',(w-H,yc),(w-H,ybot)))],yc
def bowl(w,r,top=None):
    c,yc=arch(w,r,top)
    return [c[0],stroke(('A',(w-H-r,yc),r,90-math.degrees(TH),0),('L',(w-H,yc),(w-H,H+r)),('A',(w-H-r,H+r),r,0,-90),('L',(w-H-r,H),(H,H)))]
def stem(y0,y1,slant=False,x=0):
    return poly((x,y0),(x+70,y0),(x+70,y1-(70*SL if slant else 0)),(x,y1))
def dot(x,y=590): return poly((x,y+70*SL/2),(x+70,y-70*SL/2),(x+70,y+76-70*SL/2),(x,y+76+70*SL/2))
def diag(p,q,y0,y1):    # 中心線p→qの直線を水平に切る
    s=(q[0]-p[0])/(q[1]-p[1]);h=H*math.sqrt(1+s*s);f=lambda y:p[0]+(y-p[1])*s
    return poly((f(y0)-h,y0),(f(y0)+h,y0),(f(y1)+h,y1),(f(y1)-h,y1))

G={}
_src=TTFont(sys.argv[1])
def CAP(g):
    r=RecordingPen();_src.getGlyphSet()[g].draw(r);out=[]
    for op,a in r.value:
        if op=='moveTo': out.append((a[0],[],'raw'))
        elif op=='lineTo': out[-1][1].append(('l',a[0]))
        elif op=='curveTo': out[-1][1].append(('c',*a))
    return [rev(c)+('raw',) for c in out]   # 元の字は時計回りなので向きを揃える
def rev(c):
    P=[c[0]]+[o[-1] for o in c[1]]
    return (P[-1],[('l',P[i]) if c[1][i][0]=='l' else ('c',c[1][i][2],c[1][i][1],P[i]) for i in range(len(P)-2,-1,-1)])
BW=410; NW=370
b_=bowl(BW,(X+PT-H*SEC-SL*(BW-H)-H)/(1+SEC-SL),X+PT)   # 丸は直線を挟まない円のまま
G['b']=([stem(0,ASC)]+b_,60,40)
G['p']=([stem(DSC,X+PT,1)]+b_,60,40)
rb=rot(b_,BW)
rstem=lambda y0,y1:rot([stem(X-y1,X-y0+(PT if y0==0 else 0),y0==0)],BW)
G['d']=(rstem(0,ASC)+rb,40,60)
G['q']=(rstem(DSC,X)+rb,40,60)
G['a']=(rstem(0,X)+rb,40,60)
gr=145
G['g']=(rb+[stroke(('L',(BW-H,X),(BW-H,DSC-OV+H+gr)),('A',(BW-H-gr,DSC-OV+H+gr),gr,0,-140))],40,60)
n=arch(NW,145,X+PT)[0]
G['n']=([stem(0,X+PT,1)]+n,60,58)
G['h']=([stem(0,ASC)]+n,60,58)
G['u']=(rot([stem(0,X+PT,1)]+n,NW),58,60)
MW=325; ma=arch(MW,125,X+PT)[0]
# mは2つの肩をどちらも丸く落とし、2つ目は中央ステムから切り離して立ち上げる(作者の選択)
G['m']=([stem(0,X+PT,1)]+ma+shift(ma,MW-70),60,58)
G['r']=([stem(0,X+PT,1),bar(0,262,X+PT)],60,12)
OW=X+2*OV;   # o/c/eは真円
r=OW/2-H; yt=X+OV-H-r; yb=-OV+H+r; cx=OW/2
G['o']=(ring(0,-OV,OW,X+OV),40,40)
G['c']=([stroke(('A',(cx,yt),r,38,180),('L',(H,yt),(H,yb)),('A',(cx,yb),r,180,322))],40,22)
ey=352
G['e']=([stroke(('L',(OW-H,ey-OW*SL-H*SEC+2),(OW-H,yt)),('A',(cx,yt),r,0,180),('L',(H,yt),(H,yb)),('A',(cx,yb),r,180,312)),
         band(H,OW,ey-H*SL)],40,34)
# s: 大文字Sと同じく全体を約20°傾けた2円
th=d2r(-20.1);ux,uy=math.cos(th),math.sin(th);vx,vy=-uy,ux
A=12;sr=((X+2*OV)/2-H+uy*A)/(vy+1);CC=66
T=lambda u,v:(165+u*ux+v*vx,X/2+u*uy+v*vy);D=-20.1
G['s']=([stroke(('L',T(CC,2*sr),T(-A,2*sr)),('A',T(-A,sr),sr,90+D,270+D),('L',T(-A,0),T(A,0)),('A',T(A,-sr),sr,90+D,-90+D),('L',T(A,-2*sr),T(-CC,-2*sr)))],36,36)
fr=105;a=90-math.degrees(TH);fx=95
fc=(fx+H+fr,ASC+OV-H-fr)
tp=(fc[0]+fr*math.cos(d2r(a)),fc[1]+fr*math.sin(d2r(a)))
G['f']=([stroke(('L',(fx+H,0),(fx+H,fc[1])),('A',fc,fr,180,a),('L',tp,(tp[0]+45,tp[1]-45*SL))),bar(fx,fx+205,X-22),
         poly((fx-75+70*math.sin(TH)*0,X-22+75*SL),(fx+10,X-22-10*SL),(fx+10,X-22-10*SL-70*SEC),(fx-75-70*math.sin(TH),X-22+75*SL-70*math.cos(TH)))],18,6)
def foot(x,top,r=105,l=40): return stroke(('L',(x+H,top),(x+H,H+r)),('A',(x+H+r,H+r),r,180,270),('L',(x+H+r,H),(x+H+r+l,H)))
G['l']=([stem(0,ASC)],60,60)
tc=G['f'][0][1:]
G['t']=([rect(fx,0,fx+70,640)]+tc,18,14)
G['i']=([stem(0,X),dot(0)],60,60)
jr=110
G['j']=([stroke(('L',(200,X),(200,DSC-OV+H+jr)),('A',(200-jr,DSC-OV+H+jr),jr,0,-125)),dot(165)],-40,60)
# k: Kの比率と、ステムへ滑り込む継ぎ
ky=235;kx=165
ka=diag((kx,ky),(kx+142,X),ky-40,X);kl=diag((kx,ky),(kx+152,0),0,ky+40)
def clipx(c,x): return c
G['k']=([stem(0,ASC),diag((kx-14,ky-8),(kx+134,X),ky-8,X),diag((kx-14,ky+8),(kx+146,0),0,ky+8),
         ((70,ky+35),[('l',(70,ky-35)),('c',(92,ky-35),(112,ky-31),(kx-35,ky-22)),('l',(kx+4,ky+8)),('l',(kx+4,ky+66)),('c',(kx-18,ky+45),(110,ky+35),(70,ky+35))])],60,18)
def vee(w,hgt=X,ap=-13):
    hw=w/2; # 外側の線: (0,hgt)→(hw,ap)
    s=hw/(hgt-ap); t=70*math.sqrt(1+s*s)
    iy=ap+t/s
    return poly((0,hgt),(hw,ap),(w,hgt),(w-t,hgt),(hw,iy),(t,hgt))
G['v']=([vee(420)],18,18)
s=210/(X+13);yy0=DSC; t=70*math.sqrt(1+s*s)
# y: 長い右画は左下へ。左画はその側面に刺さる
fxr=lambda y:420-(X-y)*s
G['y']=([poly((fxr(yy0)-t,yy0),(fxr(yy0),yy0),(420,X),(420-t,X)),poly((0,X),(t,X),((420+t)/2,X-(420-t)/(2*s)),((420-t)/2,X-(420-t)/(2*s)))],18,18)
# w: 中央の山はW同様に低く、斜めに切る
def wee(w):
    ax=w*.2786;s=(ax)/(X+14);t=70*math.sqrt(1+s*s); my=310; mx=w/2
    # 内側斜線の勾配
    s2=.50;t2=70*math.sqrt(1+s2*s2)
    L=[poly((0,X),(t,X),(ax+t*.5,-14+ (t*.5)/s*0+0),(ax,-14))]
    out=lambda m:[(p if not m else (w-p[0],p[1])) for p in [(0,X),(t,X)]]
    # 外線/内線の交点で谷を作る
    cx_=ax; inner_low=lambda y:ax+(y+14)*s2
    # 内側の谷: x=t+(X-y)*s と x=ax-t2+(y+14)*s2
    yv=(t+X*s-ax+t2-14*s2)/(s+s2); xv=t+(X-yv)*s
    def peak(y,): return ax-t2+(y+14)*s2
    # 山の頂: 左右の上辺を右下がりで切る
    yl=my; xl=peak(yl)
    f=lambda y:w-peak(y)
    # 右側の切り口: 勾配.39
    g=.39; yr=(yl+g*xl-g*(w-ax+t2)+g*14*s2)/(1-g*s2); xr=f(yr)
    yb_=(mx-ax)/s2-14
    return poly((0,X),(t,X),(xv,yv),(xl,yl),(xr,yr),(w-xv,yv),(w-t,X),(w,X),(w-ax,-14),(mx,yb_),(ax,-14))
G['w']=([wee(590)],18,18)
xw=390
def ex(w):
    s=1
    for _ in range(60): s=(w-70*math.sqrt(1+s*s))/X
    h=70*math.sqrt(1+s*s)
    return [poly((0,0),(h,0),(w,X),(w-h,X)),poly((0,X),(h,X),(w,0),(w-h,0))]
G['x']=(ex(400),18,18)
zw=370;m=1.6
for _ in range(80): m=(X+70*math.sqrt(1+m*m))/zw
G['z']=([poly((0,0),(zw,0),(zw,70),(zw-(X-70)/m,70),(zw,X),(0,X),(0,X-70),((X-70)/m,X-70))],32,32)

# ---- 数字 (高さ700、等幅540) ----
C=700; N={}
def arcs(cx,cy,r): return [stroke(('A',(cx,cy),r,0,180)),stroke(('A',(cx,cy),r,180,360))]
N['zero']=[stroke(('L',(385,350),(385,499)),('A',(210,499),175,0,180),('L',(35,499),(35,350))),
           stroke(('L',(35,350),(35,201)),('A',(210,201),175,180,360),('L',(385,201),(385,350))),band(35,385,350+35*SEC+175*SL)]
N['zero.ss01']=ring(0,-OV,420,C+OV)   # 斜線なしの0
N['one']=[rect(130,0,200,C),poly((0,631),(33,569.5),(165,639.5),(165,C),(130,C))]
def cutdiag(x,y,dx,dy,y0):   # (x,y)から(dx,dy)方向、下端y0で水平切り。上端は直角
    L=math.hypot(dx,dy);nx,ny=-dy/L*H,dx/L*H
    f=lambda px,py:(px+(y0-py)*dx/dy,y0)
    a,b=(x+nx,y+ny),(x-nx,y-ny);return poly(a,f(*a),f(*b),b)
ph=-35;p2=(210+175*math.cos(d2r(ph)),499+175*math.sin(d2r(ph)))
_x2=p2[0]-p2[1]*k(-d2r(ph))-H/math.cos(d2r(ph))
N['two']=[stroke(('A',(210,499),175,158,ph)),cutdiag(*p2,math.sin(d2r(ph)),-math.cos(d2r(ph)),0),poly((_x2,0),(420,0),(420,70),(_x2+70*k(-d2r(ph)),70))]
_s3=179/304;_r3=384+H*math.sqrt(1+_s3*_s3)
N['three']=[poly((15,630),(_r3-70*_s3,630),(_r3,C),(15,C)),diag((205,396),(384,700),361,C),stroke(('A',(200,211),185,90,-150))]
_t=70*math.sqrt(1+(270/508)**2)
_x4=70*SEC*(270/508)/(1+SL*270/508)
_b4=bar(0,425,192+70*SEC);_b4=((0,192),[('l',_b4[1][1][1]),('l',_b4[1][2][1]),('l',(_x4,192+_x4*508/270))])
N['four']=[poly((0,192),(_t,192),(270+_t,C),(270,C)),_b4,rect(200+_t,0,270+_t,C)]
c5,y5=arch(400,165,465)
N['five']=[rect(0,630,375,C),rect(0,402,70,C),c5[0],stroke(('A',(200,y5),165,90-math.degrees(TH),0),('L',(365,y5),(365,191)),('A',(200,191),165,0,-150))]
X6=490;c6,y6=arch(420,175,X6)
N['six']=[stroke(('A',(210,499),175,42,180),('L',(35,499),(35,201)),('A',(210,201),175,180,360),('L',(385,201),(385,y6))),
          stroke(('A',(210,y6),175,90-math.degrees(TH),0)),poly((35,X6-35*SL),(35,X6-35*SL-70*SEC),c6[0][1][1][1],c6[0][1][2][1])]
N['nine']=rot(N['six'],420,C)
_s=.5;_t7=70*math.sqrt(1+_s*_s)
N['seven']=[poly((0,630),(405-70*_s,630),(405,C),(0,C)),poly((405-C*_s-_t7,0),(405-C*_s,0),(405,C),(405-_t7,C))]
N['eight']=arcs(210,201,175)+arcs(210,525,149)
# ---- 約物 ----
P0={}
pt=[poly((0,0),(70,0),(70,66),(0,66+70*SL))]          # 点の上辺もi/jと同じ傾き
cm=[poly((15,0),(15,66+70*SL),(85,66),(85,0),(38,-118),(-18,-118))]
up=lambda c,y:shift(c,0,y)
P0['period']=(pt,55,55); P0['comma']=(cm,40,55)
P0['colon']=(pt+up(pt,330),55,55); P0['semicolon']=(cm+shift(pt,15,330),40,55)
P0['ellipsis']=(pt+shift(pt,190)+shift(pt,380),55,55)
P0['exclam']=([rect(0,200,70,C)]+pt,65,65)
P0['question']=([stroke(('A',(185,524),150,160,-60),('A',(185+270*.5,524-270*math.sin(d2r(60))),120,120,180),('L',(200,290.2),(200,195)))]+shift(pt,165),30,30)
tick=[poly((0,470),(70,470-70*SL),(70,C-70*SL),(0,C))]
P0['quotesingle']=(tick,50,50); P0['quotedbl']=(tick+shift(tick,130),50,50)
qr=up(cm,C-66-70*SL); ql=mp(qr,lambda p:(100-p[0],2*605-p[1]))
P0['quoteright']=(qr,40,40);P0['quoteleft']=(ql,40,40)
P0['quotedblright']=(qr+shift(qr,135),40,40);P0['quotedblleft']=(ql+shift(ql,135),40,40)
P0['hyphen']=([rect(0,215,230,285)],50,50)
P0['endash']=([rect(0,215,420,285)],50,50);P0['emdash']=([rect(0,215,820,285)],50,50)
par=[stroke(('A',(520+H,300),520,136,224))]
P0['parenleft']=(par,60,20);P0['parenright']=(mp(par,lambda p:(200-p[0],p[1])),20,60)
P0['slash']=([diag((0,-100),(330,750),-100,750)],20,20)
UNI=dict(period='.',comma=',',colon=':',semicolon=';',ellipsis='\u2026',exclam='!',question='?',quotesingle="'",quotedbl='"',
 quoteright='\u2019',quoteleft='\u2018',quotedblright='\u201d',quotedblleft='\u201c',hyphen='-',endash='\u2013',emdash='\u2014',
 parenleft='(',parenright=')',slash='/',**{g:str(i) for i,g in enumerate('zero one two three four five six seven eight nine'.split())})
RAW={'o','O','zero.ss01'}
for g,c in N.items(): G[g]=(c,None,540)
G.update(P0)

# ---- Futura寄せで描き直す大文字 (丸は広く真円に近く、E/F/Lは細く) ----
OC=640;ro=OC/2-H;cyt=C+OV-H-ro;cyb=-OV+H+ro;co=OC/2
U={}
U['O']=(ring(0,-OV,OC,C+OV),45,45)
cstk=stroke(('A',(co,cyt),ro,42,180),('L',(H,cyt),(H,cyb)),('A',(co,cyb),ro,180,318))
U['C']=([cstk],45,25)
gT=(co+(ro+H)*math.cos(d2r(-10)),cyb+(ro+H)*math.sin(d2r(-10)))
gl=lambda L,d:(gT[0]-L*math.cos(TH)-d*math.sin(TH),gT[1]+L*math.sin(TH)-d*math.cos(TH))
U['G']=([stroke(('A',(co,cyt),ro,56,180),('L',(H,cyt),(H,cyb)),('A',(co,cyb),ro,180,350)),poly(gT,gl(300,0),gl(300,70),gl(45,70))],45,45)
oo=[stroke(('A',(co,cyt),ro,0,180),('L',(H,cyt),(H,cyb)),('A',(co,cyb),ro,180,360),('L',(OC-H,cyb),(OC-H,cyt)))]
oo=[stroke(('A',(co,cyt),ro,0,180),('L',(H,cyt),(H,350))),stroke(('L',(H,350),(H,cyb)),('A',(co,cyb),ro,180,360),('L',(OC-H,cyb),(OC-H,cyt)))]
U['Q']=(oo+[stroke(('L',(365,219),(660,35)))],45,28)
D_=[stem(0,C+PT,1)]+bowl(540,236,C+PT)
U['D']=(D_,70,45)
U['E']=([rect(0,0,70,C),rect(0,0,365,70),rect(0,630,315,C),bar(35,285,447+35*SL)],70,38)
U['F']=([rect(0,0,70,C),rect(0,630,300,C),bar(35,272,412+35*SL)],70,28)
U['L']=([rect(0,0,70,C),rect(0,0,345,70)],70,32)
G.update(U)

# ---- 追加の記号 ----
P1={}
P1['ampersand']=([stroke(('A',(215,565),109,-40,215)),cutdiag(215+109*math.cos(d2r(215)),565+109*math.sin(d2r(215)),-math.sin(d2r(215)),math.cos(d2r(215)),0),
   stroke(('L',(298.5,495),(142.2,308.6)),('A',(274,198),172,140,372))],45,30)
P1['at']=([stroke(('A',(345,290),122,0,180),h=26),stroke(('A',(345,290),122,180,360),h=26),
   stroke(('L',(467,435),(467,215)),('A',(586,215),119,180,360),('L',(705,215),(705,290)),('A',(370,290),335,0,303),h=26)],45,45)
so=lambda x,y,r,h:[stroke(('A',(x,y),r,0,180),h=h),stroke(('A',(x,y),r,180,360),h=h)]
P1['percent']=(so(120,555,90,32)+so(560,145,90,32)+[diag((170,0),(510,C),0,C)],40,40)
P1['plus']=([rect(0,265,380,335),rect(155,110,225,490)],60,60)
P1['minus']=([rect(0,265,380,335)],60,60)
P1['equal']=([rect(0,180,380,250),rect(0,350,380,420)],60,60)
P1['plusminus']=([rect(0,315,380,385),rect(155,160,225,540),rect(0,0,380,70)],60,60)
xx=lambda a,b:stroke(('L',a,b))
P1['multiply']=([xx((25,135),(355,465)),xx((25,465),(355,135))],60,60)
P1['divide']=([rect(0,265,380,335)]+shift(pt,155,420)+shift(pt,155,95),60,60)
lt=[poly((0,335),(0,265),(380,90),(380,167),(92,300),(380,433),(380,510))]
P1['less']=(lt,60,60);P1['greater']=(mp(lt,lambda p:(380-p[0],p[1])),60,60)
P1['asterisk']=([stroke(('L',(150+140*math.cos(d2r(a)),575+140*math.sin(d2r(a))),(150-140*math.cos(d2r(a)),575-140*math.sin(d2r(a)))),h=30) for a in (90,30,-30)],35,35)
P1['numbersign']=([diag((110,0),(190,C),0,C),diag((330,0),(410,C),0,C),bar(0,520,540),bar(0,520,330)],35,35)
P1['dollar']=(CAP('S')+[rect(222,640,292,790),rect(222,-95,292,50)],45,45)
P1['cent']=(G['c'][0]+[rect(OW/2-35,X-40,OW/2+35,X+110),rect(OW/2-35,-110,OW/2+35,40)],45,30)
P1['yen']=(CAP('Y')+[bar(90,445,322),bar(90,445,192)],25,25)
P1['Euro']=(shift([cstk],60)+[bar(0,400,470),bar(0,400,335)],25,30)
P1['sterling']=([stroke(('A',(265,525),149,25,180),('L',(116,525),(116,35))),rect(20,0,420,70),bar(20,340,400)],35,35)
R_=lambda g,k_,dx,dy:mp(CAP(g),lambda p:(p[0]*k_+dx,p[1]*k_+dy))
def raw(cs): return [(c[0],c[1],'raw') for c in cs]
P1['copyright']=(so(350,350,335,24)+[stroke(('A',(350,350),150,45,315),h=26)],45,45)
P1['registered']=(so(350,350,335,24)+raw(R_('R',.5,220,175)),45,45)
P1['trademark']=(raw(R_('T',.48,0,364))+raw(R_('M',.48,250,364)),40,40)
P1['degree']=(so(95,605,70,28),35,35)
P1['periodcentered']=(shift(pt,0,265),60,60)
P1['bullet']=(so(95,300,48,48.0),50,50)
P1['underscore']=([rect(0,-120,500,-50)],0,0)
P1['bar']=([rect(0,-120,70,ASC)],90,90)
P1['backslash']=(mp(P0['slash'][0],lambda p:(330-p[0],p[1])),20,20)
brk=[rect(0,-120,70,ASC),rect(0,-120,190,-50),rect(0,ASC-70,190,ASC)]
P1['bracketleft']=(brk,70,25);P1['bracketright']=(mp(brk,lambda p:(190-p[0],p[1])),25,70)
m_=330
brc=[stroke(('L',(250,ASC-35),(220,ASC-35)),('A',(220,ASC-135),100,90,180),('L',(120,ASC-135),(120,m_+70))),
     poly((85,m_+75),(85,m_+50),(20,m_),(85,m_-50),(85,m_-75),(155,m_-75),(155,m_-16),(134,m_),(155,m_+16),(155,m_+75)),
     stroke(('L',(120,m_-70),(120,-20)),('A',(220,-20),100,180,270),('L',(220,-120),(250,-120)))]
P1['braceleft']=(brc,30,25);P1['braceright']=(mp(brc,lambda p:(250-p[0],p[1])),25,30)
P1['asciicircum']=([poly((0,430),(75,430),(160,605),(245,430),(320,430),(195,C),(125,C))],40,40)
tl=[poly((-130,0),(-60,41),(75,0),(130,70),(130,118),(60,77),(-75,118),(-130,48))]
P1['asciitilde']=(mp(tl,lambda p:(p[0]*1.45+188,(p[1]-59)*1.1+300)),55,55)
P1['exclamdown']=(rot(P0['exclam'][0],70,X+20),65,65)
P1['questiondown']=(rot(P0['question'][0],370,X+20),30,30)
chv=lambda x:poly((x,230),(x+150,60),(x+235,60),(x+85,230),(x+235,400),(x+150,400))
gq=lambda cs,w:mp(cs,lambda p:(w-p[0],p[1]))
P1['guilsinglleft']=([chv(0)],40,40);P1['guilsinglright']=(gq([chv(0)],235),40,40)
P1['guillemotleft']=([chv(0),chv(175)],40,40);P1['guillemotright']=(gq([chv(0),chv(175)],410),40,40)
P1['mu']=(G['u'][0]+[rect(0,DSC,70,X)],60,60)
for g_,n_ in (('onesuperior','one'),('twosuperior','two'),('threesuperior','three')):
    P1[g_]=(mp(N[n_],lambda p:(p[0]*.55,p[1]*.55+320)),30,30)
# ---- 合字・北欧・独語など ----
tail=[poly((co-20,10),(co+50,10),(co-5,-170),(co-65,-170))]
P1['Ccedilla']=([cstk]+tail,45,25);P1['ccedilla']=(G['c'][0]+shift(tail,OW/2-co),40,22)
oc=so(OW/2,X/2,OW/2-H,H)
P1['oslash']=(oc+[stroke(('L',(15,-25),(OW-15,X+25)),h=28)],25,25)
P1['Oslash']=(oo+[stroke(('L',(60,-30),(OC-60,C+30)),h=30)],45,45)
P1['Eth']=(shift(D_,60)+[bar(0,300,425)],10,45);P1['Dcroat']=P1['Eth']
P1['Thorn']=([rect(0,0,70,C)]+shift(bowl(400,150,X),0,120),70,40)
P1['thorn']=([stem(DSC,ASC)]+b_,60,40)
P1['eth']=(oc+[poly((95,ASC),(180,ASC),(391,390),(315,390)),stroke(('L',(110,600),(365,715)),h=28)],40,40)
P1['dotlessi']=([stem(0,X)],60,60)
P1['AE']=(CAP('A')+[rect(410,0,760,70),rect(410,630,715,C),bar(440,690,447)],20,38)
P1['ae']=(rstem(0,X)+rb+[stroke(('L',(760,172),(760,230)),('A',(565,230),195,0,90),('L',(565,425),(375,425))),
   stroke(('L',(375,35),(565,35)),('A',(565,230),195,270,312)),band(375,795,206+420*SL)],40,34)
P1['oe']=(oc+shift(G['e'][0],OW-72),40,34)
P1['OE']=([stroke(('L',(460,665),(311,665)),('A',(311,389),276,90,180),('L',(35,389),(35,311)),('A',(311,311),276,180,270),('L',(311,35),(460,35))),
   rect(430,0,500,C),rect(430,0,795,70),rect(430,630,745,C),bar(465,715,447)],45,38)
c7,y7=arch(400,152,528)
tx7=400-H-152
P1['germandbls']=([stroke(('L',(35,0),(35,616)),('A',(164,616),129,180,-45)),
   poly((104,423),(230.5,549.5),(279.9,500.1),(235.7,455.9),c7[0][1][2][1],c7[0][1][1][1]),
   stroke(('A',(tx7,y7),152,90-math.degrees(TH),0),('L',(365,y7),(365,178)),('A',(tx7,178),152,0,-110))],60,40)
G.update(P1)
# アクセント (中心x=0, 下端y=0)
MK={}
MK['\u0301']=[poly((-62,0),(8,0),(72,112),(-8,112))]
MK['\u0300']=mp(MK['\u0301'],lambda p:(-p[0],p[1]))
MK['\u0302']=[poly((-118,0),(-38,112),(38,112),(118,0),(38,0),(0,56),(-38,0))]
MK['\u030c']=mp(MK['\u0302'],lambda p:(p[0],112-p[1]))
MK['\u0303']=tl
MK['\u0304']=[rect(-120,20,120,84)]
dd=poly((0,11),(70,-11+0),(70,65),(0,87)); MK['\u0308']=shift([dd],-112)+shift([dd],42)
MK['\u030a']=None
rg=ring(-76,-8,76,144)
def small_ring():
    o_=ring(-78,-10,78,146)[0]; i_=ring(-78-36,-10-36,78+36,146+36)[1]; return [o_,i_]
MK['\u030a']=small_ring()
P1['grave']=(shift(MK['\u0300'],0,590),50,50);G['grave']=P1['grave']
import unicodedata
from fontTools.agl import UV2AGL
COMP='ÀÁÂÃÄÅÈÉÊËÌÍÎÏÑÒÓÔÕÖÙÚÛÜÝŸŠŽĆČŃŇŚŘĚŹĀĒĪŌŪàáâãäåèéêëìíîïñòóôõöùúûüýÿšžćčńňśřěźāēīōū'
AX={'A':365,'N':315}   # Aは頂点が右に寄るので印も寄せる

def orient(c):
    pts=[c[0]]+[o[-1] for o in c[1]]
    a=sum(p[0]*q[1]-q[0]*p[1] for p,q in zip(pts,pts[1:]+pts[:1])); return a
def draw(cs,pen):
    for s,ops,*_ in cs:
        pen.moveTo(s)
        for o in ops: pen.lineTo(o[1]) if o[0]=='l' else pen.curveTo(*o[1:])
        pen.closePath()
def fwd(c):
    if len(c)>2: return c[:2]
    if orient(c)>0: return c
    P=[c[0]]+[o[-1] for o in c[1]]
    return (P[-1],[('l',P[i]) if c[1][i][0]=='l' else ('c',c[1][i][2],c[1][i][1],P[i]) for i in range(len(P)-2,-1,-1)])
def union(name,cs):
    if name in RAW: res=cs
    else:
        g=BooleanGlyph();bp=g.getPointPen()
        draw([fwd(c) for c in cs],SegmentToPointPen(bp)); g=g.removeOverlap()
        rec=RecordingPen();g.draw(rec);return rec
    rec=RecordingPen();draw(res,rec);return rec

def rnd(rec):
    r=RecordingPen();r.value=[(op,tuple((round(x),round(y)) for x,y in a)) for op,a in rec.value]
    out=[];cur=None
    for op,a in r.value:             # 丸めで生じた長さ0の線を除く
        if op=='lineTo' and a[0]==cur: continue
        out.append((op,a)); cur=a[-1] if a else cur
    r.value=out;return r

def main(src,dst):
    f=TTFont(src); cff=f['CFF '].cff; top=cff.topDictIndex[0]; cs=top.CharStrings
    priv=top.Private; gs=cff.GlobalSubrs
    order=list(f.getGlyphOrder()); f['hmtx'].metrics
    caps_before={g:_rec(f,g) for g in order if g not in U}
    FIN={};new=[]
    def put(g,rec,adv):
        bp=BoundsPen(None);rec.replay(bp);p=T2CharStringPen(adv,None);rec.replay(p);c=p.getCharString(priv,gs)
        if g in cs.charStrings: cs[g]=c
        else:
            cs.charStringsIndex.append(c);cs.charStrings[g]=len(cs.charStringsIndex)-1
            if g not in top.charset: top.charset.append(g)
            new.append(g)
        f['hmtx'].metrics[g]=(adv,round(bp.bounds[0])); FIN[g]=(rec,adv,bp.bounds)
    for g,(shapes,ls,rs) in G.items():
        rec=union(g,shapes);bp=BoundsPen(None);rec.replay(bp);x0,_,x1,_=bp.bounds
        if ls is None: ls=(rs-(x1-x0))/2; rs=ls   # 等幅の中央に置く
        dx=(ls if g=='j' else ls-x0)
        r2=RecordingPen();r2.value=[(op,tuple((x+dx,y) for x,y in a)) for op,a in rec.value]
        put(g,rnd(r2),round(x1+dx+rs))
    cmap=dict({ord(UNI.get(g,g)):g for g in G if len(UNI.get(g,g))==1})
    from fontTools.agl import AGL2UV as AGL; AGL={**AGL,'onesuperior':0xb9,'twosuperior':0xb2,'threesuperior':0xb3}
    for g in P1: cmap[{'mu':0xb5,'periodcentered':0xb7,'macron':0xaf}.get(g) or AGL[g]]=g
    for ch in COMP:
        b,m=unicodedata.normalize('NFD',ch);bg='dotlessi' if b=='i' else b
        if bg in FIN: rec,adv,bb=FIN[bg]
        else:
            rec=RecordingPen();f.getGlyphSet()[bg].draw(rec);adv=f['hmtx'][bg][0];bp=BoundsPen(None);rec.replay(bp);bb=bp.bounds
        x=AX.get(b,(bb[0]+bb[2])/2); y=(C+50 if b.isupper() else X+78)-(12 if m=='\u030a' and b.isupper() else 0)
        mr=RecordingPen();draw(shift([c if m=='\u030a' else fwd(c) for c in MK[m]],x,y),mr)
        r2=RecordingPen();r2.value=list(rec.value)+rnd(mr).value
        mb=BoundsPen(None);mr.replay(mb);a,z=mb.bounds[0],mb.bounds[2]
        sh=max(0,round(10-a)) if bg in('dotlessi','I') else 0; ad=max(adv+sh,round(z+sh+10))
        if sh: r2.value=[(op,tuple((p+sh,q) for p,q in t)) for op,t in r2.value]
        n_=UV2AGL[ord(ch)];put(n_,r2,ad);cmap[ord(ch)]=n_;FAM.setdefault(b,[]).append(n_)
    cmap[0xa0]='space';cmap[0x3bc]='mu'
    low=list(FIN); f.setGlyphOrder(order+new)
    nominal=getattr(priv,'nominalWidthX',0);default=getattr(priv,'defaultWidthX',0)
    assert nominal==0, nominal
    for t in f['cmap'].tables:
        t.cmap.update(cmap)
    f['maxp'].numGlyphs=len(f.getGlyphOrder())
    o=f['OS/2'];o.sxHeight=X;o.ulUnicodeRange1|=1<<31
    adv=[f['hmtx'][g][0] for g in f.getGlyphOrder()];o.xAvgCharWidth=round(sum(adv)/len(adv))
    f['head'].fontRevision=0.501
    for n in f['name'].names:
        if n.nameID==5:n.string='Version 0.501'
        if n.nameID==3:n.string='DiaguturaSans-Light-0.501'
    if hasattr(top,'version'): top.version='0.501'
    addOpenTypeFeaturesFromString(f,kern())
    o.recalcUnicodeRanges(f);o.ulCodePageRange1|=1;o.usMaxContext=2   # Latin 1対応を宣言
    f.save(dst)
    g2=TTFont(dst)
    assert all(_rec(g2,g)==v for g,v in caps_before.items()),'caps changed'
    print('ok: 描き直し対象(C D E F G L O Q)以外の大文字は不変',{g:g2['hmtx'][g][0] for g in low})
def _rec(f,g):
    r=RecordingPen();f.getGlyphSet()[g].draw(r);return r.value,f['hmtx'][g]
FAM={}
KERN="""languagesystem DFLT dflt; languagesystem latn dflt;
@rnd=[a c d e g o q]; @dia=[v w y]; @sh=[m n p r s u x z];
feature kern {
 pos [T] @rnd -70; pos [T] @sh -55; pos [T] @dia -45;
 pos [V W Y] @rnd -35; pos [V W Y] @sh -20;
 pos [P F] @rnd -25;
 pos [L] @dia -40;
 pos [r] @rnd -14;
 pos @dia @rnd -12; pos [b e o p] @dia -10;
 pos [k x] @rnd -12;
 pos [T V W Y P F] [period comma ellipsis] -80; pos [v w y r] [period comma ellipsis] -40;
 pos [T V W Y] [hyphen endash emdash] -40; pos [L] [quoteright quotesingle] -60;
} kern;"""
import re
def kern():
    # 各クラスにアクセント付きを加える(母音の上の印が大文字に当たる組は元の値を半分に)
    ex=lambda b:[b]+FAM.get(b,[])
    def cl(m): return '['+' '.join(sum((ex(t) for t in m.group(1).split()),[]))+']'
    body=KERN.replace('} kern;',' pos [L] [T V Y] -60; pos [T V W Y P F] [A AE] -55; pos [A] [T] -10;\n} kern;')
    out=[]
    for line in body.split('\n'):
        out.append(re.sub(r'\[([^\]]+)\]',cl,line) if line.strip().startswith(('pos','@')) else line)
    # T/V/W/Y と印付き小文字は詰めない
    body='\n'.join(out)
    return body+'\nfeature ss01 { sub zero by zero.ss01; } ss01;'
if __name__=='__main__': main(*sys.argv[1:])

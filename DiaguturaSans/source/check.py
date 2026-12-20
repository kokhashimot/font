"""書き出したフォントの自動検査。  python check.py"""
import sys
from pathlib import Path
from fontTools.ttLib import TTFont
from fontTools.pens.boundsPen import BoundsPen
from fontTools.pens.areaPen import AreaPen
from fontTools.pens.recordingPen import RecordingPen
sys.stdout.reconfigure(encoding='utf-8')
OUT=Path(__file__).resolve().parent.parent; N='DiaguturaSans-Light'
F={k:TTFont(OUT/p) for k,p in dict(OTF=f'{N}.otf',TTF=f'{N}.ttf',WOFF2=f'web/{N}.woff2',WOFF=f'web/{N}.woff').items()}
bad=0
def test(name,errs):
    global bad; errs=list(errs); bad+=bool(errs); print('OK  ' if not errs else 'NG  ',name,*(errs[:12]))
def bounds(f,g): p=BoundsPen(f.getGlyphSet()); f.getGlyphSet()[g].draw(p); return p.bounds
def area(f,g): p=AreaPen(f.getGlyphSet()); f.getGlyphSet()[g].draw(p); return abs(p.value)
o=F['OTF']; cm=o.getBestCmap(); names=o.getGlyphOrder()
test('ASCIIが全部ある',[chr(c) for c in range(0x20,0x7f) if c not in cm])
test('4形式の収録文字が同じ',[k for k,f in F.items() if f.getBestCmap()!=cm])
test('4形式の字幅が同じ',[(k,g) for k,f in F.items() for g in names if f['hmtx'][g][0]!=o['hmtx'][g][0]])
test('4形式の版番号が同じ',[k for k,f in F.items() if f['name'].getDebugName(5)!=o['name'].getDebugName(5)])
test('4形式にカーニングとss01がある',[k for k,f in F.items() if 'GPOS' not in f or 'GSUB' not in f])
test('TTFの形がOTFと一致(面積差0.5%未満)',[g for g in names if area(o,g) and abs(area(F['TTF'],g)-area(o,g))/area(o,g)>.005])
w=o['OS/2']; b={g:bounds(o,g) for g in names}
test('上下が切れない(Windowsの行の範囲内)',[g for g,x in b.items() if x and (x[3]>w.usWinAscent or x[1]<-w.usWinDescent)])
test('空の字形がない',[g for g,x in b.items() if not x and g!='space'])
test('数字の幅がそろっている',[g for g in 'zero one two three four five six seven eight nine zero.ss01'.split() if o['hmtx'][g][0]!=540])
def heights(g,y0,y1):   # 水平な縁の高さ
    r=RecordingPen(); o.getGlyphSet()[g].draw(r); e=set(); cur=st=None
    for op,a in r.value:
        if op=='moveTo': cur=st=a[0]
        elif op=='lineTo':
            if a[0][1]==cur[1]: e.add(cur[1])
            cur=a[0]
        elif op=='curveTo': cur=a[-1]
        elif op=='closePath' and cur[1]==st[1]: e.add(cur[1])
    return e
bb=lambda g:b[o.getBestCmap()[ord(g)]] if len(g)==1 else b[g]
test('尖った角のはみ出しが14(小文字の上下、Dの上)',[g for g,(i,v) in dict(n=(3,474),m=(3,474),r=(3,474),p=(3,474),u=(1,-14),a=(1,-14),d=(1,-14),q=(3,460),D=(3,714)).items() if round(bb(g)[i])!=v])
test('丸のはみ出しが9(o O)',[g for g in 'oO' if (round(bb(g)[1]),round(bb(g)[3]))!=(-9,{'o':469,'O':709}[g])])
test('水平の横線の太さが70(z Z E F L T)',[g for g,e in dict(z={0,70,390,460},Z={0,70,630,700},E={0,70,630,700},F={630,700},L={0,70},T={630,700}).items() if not e<=heights(g,0,0)])
print(f"\n{o['name'].getDebugName(4)} {o['name'].getDebugName(5)} / {len(cm)}文字 / "+('すべて合格' if not bad else f'{bad}項目が不合格')); sys.exit(bool(bad))

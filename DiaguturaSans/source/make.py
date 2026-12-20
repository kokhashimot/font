"""全形式と確認ツールをまとめて作り直す。  python make.py
build.py の数値を直したら、これを実行するだけでよい。"""
import sys, json, base64, subprocess
from pathlib import Path
from fontTools.ttLib import TTFont, newTable
from fontTools.pens.cu2quPen import Cu2QuPen
from fontTools.pens.ttGlyphPen import TTGlyphPen

SRC=Path(__file__).resolve().parent; OUT=SRC.parent; WEB=OUT/'web'
OLD=SRC/'DiaguturaSans-Light-1.000.otf'; NAME='DiaguturaSans-Light'

def to_ttf(otf,ttf):
    f=TTFont(otf); gs=f.getGlyphSet(); order=f.getGlyphOrder(); glyphs={}
    for g in order:
        p=TTGlyphPen(None); gs[g].draw(Cu2QuPen(p,0.5,reverse_direction=True)); glyphs[g]=p.glyph()
    f['loca']=newTable('loca'); t=f['glyf']=newTable('glyf'); t.glyphOrder=order; t.glyphs=glyphs
    for g in order:
        glyphs[g].recalcBounds(t); f['hmtx'][g]=(f['hmtx'][g][0],getattr(glyphs[g],'xMin',0))
    del f['CFF ']
    m=f['maxp']; m.tableVersion=0x00010000
    for k in ('maxPoints maxContours maxCompositePoints maxCompositeContours maxTwilightPoints maxStorage maxFunctionDefs '
              'maxInstructionDefs maxStackElements maxSizeOfInstructions maxComponentElements maxComponentDepth').split(): setattr(m,k,0)
    m.maxZones=1
    f['post'].formatType=2.0; f['post'].extraNames=[]; f['post'].mapping={}
    g=f['gasp']=newTable('gasp'); g.version=1; g.gaspRange={0xFFFF:0x0A}   # ヒントなし。常に滑らかに表示
    f.sfntVersion='\x00\x01\x00\x00'; f.save(ttf)

def web(otf,flavor,dst):
    f=TTFont(otf); f.flavor=flavor; f.save(dst)

def preview(files):
    f=TTFont(files['OTF']); o=f['OS/2']
    b=lambda p:base64.b64encode(Path(p).read_bytes()).decode()
    data=dict(version=f['name'].getDebugName(5).split()[-1],fonts={k:b(p) for k,p in files.items()},old=b(OLD),
      m=dict(asc=780,cap=o.sCapHeight,x=o.sxHeight,desc=-200),
      glyphs=[[c,g,f['hmtx'][g][0]] for c,g in sorted(f.getBestCmap().items()) if c not in (0x20,0xa0)])
    t=(SRC/'preview-template.html').read_text(encoding='utf-8')
    (OUT/'preview.html').write_text(t.replace('/*DATA*/null',json.dumps(data)),encoding='utf-8')

if __name__=='__main__':
    WEB.mkdir(exist_ok=True)
    files=dict(OTF=OUT/f'{NAME}.otf',TTF=OUT/f'{NAME}.ttf',WOFF2=WEB/f'{NAME}.woff2',WOFF=WEB/f'{NAME}.woff')
    subprocess.run([sys.executable,str(SRC/'build.py'),str(OLD),str(files['OTF'])],check=True,stdout=subprocess.DEVNULL)
    to_ttf(files['OTF'],files['TTF']); web(files['OTF'],'woff2',files['WOFF2']); web(files['OTF'],'woff',files['WOFF'])
    preview(files)
    sys.exit(subprocess.run([sys.executable,str(SRC/'check.py')]).returncode)

import sys,os,io,hashlib,re,json,struct,collections,tempfile
from pathlib import Path
from pypdf import PdfReader,PdfWriter
from pypdf.generic import NameObject as N,DictionaryObject as D,NumberObject as I,FloatObject as F,ArrayObject as A,DecodedStreamObject
from reportlab.pdfbase.ttfonts import TTFontFile
import pypdfium2 as pdf, numpy as np
styles={'/Times-Roman':'times.ttf','/Times-Bold':'timesbd.ttf','/Times-Italic':'timesi.ttf','/Times-BoldItalic':'timesbi.ttf'}
fontroot=Path(os.environ.get('STUDY_FONTS',Path(os.environ.get('WINDIR',''))/'Fonts'))
def digest(b):return hashlib.sha256(b).hexdigest()
def codes(page):
 current='';use=collections.defaultdict(set)
 for vals,op in page.get_contents().operations:
  if op==b'Tf':current=str(vals[0])
  if op not in (b'Tj', b'TJ',b"'",b'"'):continue
  arr=vals[0] if op==b'TJ' else [vals[-1]]
  for word in arr:
   if isinstance(word,bytes):use[current].update(word)
   if isinstance(word,str):use[current].update(word.original_bytes)
 return use
def cmap(name,pairs):
 s=['/CIDInit /ProcSet findresource begin','12 dict begin','begincmap',
    '/CIDSystemInfo << /Registry (Adobe) /Ordering (UCS) /Supplement 0 >> def',
    '/CMapName /'+name+' def','/CMapType 2 def','1 begincodespacerange','<00> <FF>','endcodespacerange']
 for i in range(0,len(pairs),96):
  block=pairs[i:i+96];s.append(str(len(block))+' beginbfchar')
  s.extend('<%02X> <%04X>'%(raw,unicode) for raw,unicode in block);s.append('endbfchar')
 s+=['endcmap','CMapName currentdict /CMap defineresource pop','end','end']
 return ('\n'.join(s)+'\n').encode('ascii')
def addstream(w,raw,font=False):
 o=DecodedStreamObject();o.set_data(raw)
 if font:o[N('/Length1')]=I(len(raw))
 return w._add_object(o)
def replace(w,spec,used):
 old=str(spec['/BaseFont'])
 if old not in styles or '/FontDescriptor' in spec:return None
 if spec.get('/Encoding')!='/WinAnsiEncoding' or spec.get('/Subtype')!='/Type1':
  raise RuntimeError('Unsupported original encoding for '+old)
 path=fontroot/styles[old];font=TTFontFile(str(path))
 bits=struct.unpack('>H',font.get_table('OS/2')[8:10])[0]
 if bits & (2|256|512):raise RuntimeError('Font permissions do not allow this subset')
 if not used:raise RuntimeError('Unscanned font resource '+old)

 pairs=[(i,ord(bytes([i]).decode('cp1252'))) for i in sorted(used)]
 uu=[32]*(max(used)+1)
 for i,code in pairs:
  if code not in font.charToGlyph:raise RuntimeError('Missing glyph '+str(code))
  uu[i]=code
 fontbytes=font.makeSubset(uu)
 version=''.join(chr(ord('A')+v%26) for v in hashlib.sha256(fontbytes).digest()[:6])
 name=version+'+'+font.name.decode('ascii')
 fd=D({N('/Type'):N('/FontDescriptor'),N('/FontName'):N('/'+name),N('/Ascent'):F(font.ascent),N('/Descent'):F(font.descent),N('/CapHeight'):F(font.capHeight),N('/FontBBox'):A([F(x) for x in font.bbox]),N('/Flags'):I((font.flags|4|2)&~32),N('/ItalicAngle'):F(font.italicAngle),N('/StemV'):I(font.stemV),N('/FontFile2'):addstream(w,fontbytes,True)})
 spec.clear()
 spec.update({N('/Type'):N('/Font'),N('/Subtype'):N('/TrueType'),N('/BaseFont'):N('/'+name),N('/FirstChar'):I(0),N('/LastChar'):I(len(uu)-1),N('/Widths'):A([F(font.charWidths.get(x,font.defaultWidth)) for x in uu]),N('/FontDescriptor'):w._add_object(fd),N('/ToUnicode'):addstream(w,cmap(name,pairs))})
 return dict(source=old,target=name,bytes=len(fontbytes),char_count=len(used),os2_fsType=bits)
def inspect(raw):
 dr=PdfReader(io.BytesIO(raw))
 terms=[];renders=[]
 doc=pdf.PdfDocument(raw)
 for idx,entry in enumerate(dr.pages):
  pg=doc[idx];tp=pg.get_textpage()
  n=collections.Counter(str(x.type) for x in pg.get_objects())
  text=re.sub(r'\s+','',tp.get_text_bounded())
  terms.append(dict(size=list(pg.get_size()),objects=dict(n),content_sha256=digest(entry.get_contents().get_data()),text_sha256=digest(text.encode('utf-8'))))
  bm=pg.render(scale=2.5);img=bm.to_numpy().copy();renders.append(np.any(img[:,:,:3]<205,axis=2));bm.close();tp.close();pg.close()
 doc.close();return terms,renders
def embed(path):
 path=Path(path).resolve();before=path.read_bytes()
 writer=PdfWriter(clone_from=io.BytesIO(before));writer.metadata=None;faces=[];fonts={}
 for page in writer.pages:
  used=codes(page)
  for key,v in page['/Resources'].get('/Font',{}).items():
   obj=v.get_object()
   if str(obj.get('/BaseFont','')) not in styles or '/FontDescriptor' in obj:continue
   tag=id(obj)
   if tag not in fonts:fonts[tag]=(obj,set())
   fonts[tag][1].update(used[str(key)])
 if not fonts:return dict(file=path.name,status='unchanged',sha256=digest(before))
 for spec,used in fonts.values():faces.append(replace(writer,spec,used))
 stream=io.BytesIO();writer.write(stream);after=stream.getvalue()
 aa,ar=inspect(before);bb,br=inspect(after)
 if aa!=bb:
  raise RuntimeError('Content, vector, geometry or text mismatch in '+path.name+'\n'+str(aa)+'\n'+str(bb))
 for item in PdfReader(io.BytesIO(after)).pages:
  for key,obj in item['/Resources']['/Font'].items():
   face=obj.get_object()
   if 'TimesNewRoman' in str(face['/BaseFont']):assert '/FontFile2' in face['/FontDescriptor'] and '/ToUnicode' in face
 delta=[float((a^b).mean()) for a,b in zip(ar,br)]
 if max(delta)>.035:raise RuntimeError('Rendering diverged. Check the source text and label positions.')
 with tempfile.NamedTemporaryFile(dir=path.parent,prefix='.'+path.stem,suffix='.tmp',delete=False) as tmp:
  tmp.write(after);temp=tmp.name
 os.replace(temp,path)
 return dict(file=path.name,status='embedded',fonts=faces,pages=bb,changed_ink_fraction=delta,before_sha256=digest(before),sha256=digest(after))

from collections import Counter
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import pymupdf


def tag(element):
    return element.tag.rsplit("}", 1)[-1]


def characters(text):
    return Counter(re.sub(r"\s+", "", text))


def export_one(source: Path, destination: Path) -> None:

    with pymupdf.open(source) as doc:
        if doc.page_count != 1 or doc[0].get_images():
            raise ValueError(f"Expected a single vector page in {source.name}")
        page = doc[0]
        for font in page.get_fonts():
            if not any(name in font[3].replace(" ", "") for name in ("TimesNewRoman","CambriaMath")) or not doc.extract_font(font[0])[-1]:
                raise ValueError(f"Embed the text and mathematics fonts in {source.name}")
        svg = page.get_svg_image(text_as_path=False)
        pdf_text = page.get_text()

    svg = re.sub(r'font-family="TimesNewRomanPS(?:MT)?"',
                 'font-family="Times New Roman"', svg)
    svg = re.sub(r' (width|height)="([\d.]+)"', r' \1="\2pt"', svg, count=2)
    svg = svg.replace('font-family="CambriaMath"', 'font-family="Cambria Math"')
    page = ET.fromstring(svg)
    types = Counter(tag(node) for node in page.iter())
    if not types["path"] or not types["text"] or any(
            types[k] for k in ("image", "script", "foreignObject")):
        raise ValueError(f"Unexpected SVG objects in {source.name}")
    labels = [node for node in page.iter() if tag(node) == "text"]
    if any(node.get("font-family") not in ("Times New Roman","Cambria Math") for node in labels):
        raise ValueError(f"Unexpected font family in {source.name}")
    if characters("".join("".join(n.itertext()) for n in labels)) != characters(pdf_text):
        raise ValueError(f"PDF and SVG text differ in {source.name}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_bytes(svg.encode("utf-8"))



def prepare(folder):
    for source in sorted(folder.glob('Figure_*.pdf')):
        if not source.with_suffix('.fig').is_file():continue
        outcome=embed(source)
        export_one(source,source.with_suffix('.svg'))
        print(source.stem,outcome['status'],outcome.get('changed_ink_fraction'),flush=True)
if __name__=='__main__':
    if len(sys.argv)!=2:raise ValueError('Specify one figure directory.')
    loc=Path(sys.argv[1])
    prepare(loc)
    if (loc/'Figure_S16.pdf').is_file():
        from draw_balance import output as balance
        balance(loc)
        from draw_windows import output as windows
        windows(loc)
        from draw_timing import output as timing
        timing(loc)
        from draw_support import output as support
        support(loc)
        from draw_uncertainty import output as uncertainty
        uncertainty(loc)
        from draw_order import output as order
        order(loc)
    if (loc/'Figure_S24.pdf').is_file():
        from weld_bounds import output
        output(loc.parent/'Weld_response.csv')

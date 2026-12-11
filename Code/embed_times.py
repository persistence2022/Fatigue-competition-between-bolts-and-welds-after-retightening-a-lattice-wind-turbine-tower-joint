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
 writer=PdfWriter(clone_from=io.BytesIO(before));faces=[];fonts={}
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
 if max(delta)>.035:raise RuntimeError('Rendering diverged. Review required before replacement.')
 with tempfile.NamedTemporaryFile(dir=path.parent,prefix='.'+path.stem,suffix='.tmp',delete=False) as tmp:
  tmp.write(after);temp=tmp.name
 os.replace(temp,path)
 return dict(file=path.name,status='embedded',fonts=faces,pages=bb,changed_ink_fraction=delta,before_sha256=digest(before),sha256=digest(after))
if __name__=='__main__':
 files=sys.argv[1:] or [Path(__file__).resolve().parent/'figures'/f'Figure_S{i}.pdf' for i in range(1,11)]
 for p in files:print(json.dumps(embed(p),ensure_ascii=False))

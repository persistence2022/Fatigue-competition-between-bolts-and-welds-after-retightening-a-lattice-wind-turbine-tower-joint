from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET
import argparse
import posixpath

def extract(doc,count,prefix,out):
    with ZipFile(doc) as z:
        graph=ET.fromstring(z.read('word/_rels/document.xml.rels'))
        targets={n.get('Id'):n.get('Target') for n in graph if n.get('Type','').endswith('/image') and not n.get('TargetMode')}
        root=ET.fromstring(z.read('word/document.xml'))
        rid='{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed'
        media=[]
        for node in root.iter('{http://schemas.openxmlformats.org/drawingml/2006/main}blip'):
            item=targets.get(node.get(rid),'')
            if item.lower().endswith('.emf'):
                path=posixpath.normpath(posixpath.join('word',item)).lstrip('/')
                buf=z.read(path)
                if buf[40:44]!=b' EMF':
                    raise ValueError(path)
                media.append(buf)
        if len(media)!=count:
            raise ValueError('Unexpected image count in '+doc.name)
        for number,buf in enumerate(media,1):
            (out/f'Figure_{prefix}{number}.emf').write_bytes(buf)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('output',type=Path)
    p.add_argument('--documents',type=Path,default=Path(__file__).resolve().parent.parent)
    a=p.parse_args()
    if a.output.exists() and any(a.output.iterdir()):
        raise ValueError('Choose a fresh directory')
    a.output.mkdir(exist_ok=True,parents=True)
    extract(a.documents/'Main_Manuscript.docx',13,'',a.output)
    extract(a.documents/'Supplementary_Information.docx',10,'S',a.output)

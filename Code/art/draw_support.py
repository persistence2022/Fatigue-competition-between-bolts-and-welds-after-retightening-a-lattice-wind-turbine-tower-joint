from pathlib import Path
from xml.etree import ElementTree
from math import log, hypot
from struct import pack
import csv
import io
import os
import re
import sys

import pymupdf
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

ROOT = Path(__file__).resolve().parents[2]
WIDTH, HEIGHT = 510, 370
INK, LIGHT, GRID = '#242E3D', '#9BB1C6', '#D5E1E9'
BLUE, ORANGE, PURPLE, GREEN = '#0072B2', '#D55E00', '#7851A9', '#00866B'
GREY, WHITE = '#566678', '#FFFFFF'
DOTTED = (1.0, 1.2)


def table(filename):
    with (ROOT / 'Derived' / (filename + '.csv')).open(encoding='utf-8-sig', newline='') as source:
        return list(csv.DictReader(source))


class Plot:
    def __init__(self):
        fonts = Path(os.environ.get('STUDY_FONTS', Path(os.environ.get('WINDIR', '')) / 'Fonts'))
        for family, file in [('TNR', 'times.ttf'), ('TNRB', 'timesbd.ttf')]:
            pdfmetrics.registerFont(TTFont(family, str(fonts / file)))
        self.stream = io.BytesIO()
        self.pdf = canvas.Canvas(self.stream, pagesize=(WIDTH, HEIGHT), initialFontName='TNR',
                                 initialFontSize=9, pageCompression=1, invariant=1)

    def label(self, x, y, text, align='center', bold=False, angle=0):
        c = self.pdf
        c.saveState()
        c.translate(x, HEIGHT - y)
        c.rotate(angle)
        c.setFont('TNRB' if bold else 'TNR', 11 if bold else 9)
        c.setFillColor('#000000' if bold else INK)
        draw = {'center': c.drawCentredString, 'left': c.drawString, 'right': c.drawRightString}
        draw[align](0, -3.3 if bold else -2.7, str(text))
        c.restoreState()

    def line(self, x1, y1, x2, y2, colour=INK, width=0.8, dash=None):
        c = self.pdf
        c.setLineWidth(width)
        c.setStrokeColor(colour)
        if dash is None:
            c.line(x1, HEIGHT - y1, x2, HEIGHT - y2)
            return
        dx, dy = x2 - x1, y2 - y1
        length = hypot(dx, dy)
        a, p = 0, c.beginPath()
        while a < length:
            b = min(length, a + dash[0])
            p.moveTo(x1 + a * dx / length, HEIGHT - y1 - a * dy / length)
            p.lineTo(x1 + b * dx / length, HEIGHT - y1 - b * dy / length)
            a += sum(dash)
        c.drawPath(p)

    def mark(self, x, y, symbol, colour, size=2.3, solid=False):
        c = self.pdf
        y = HEIGHT - y
        c.setFillColor(colour if solid else WHITE)
        c.setStrokeColor(colour)
        c.setLineWidth(1)
        if symbol == 'o':
            c.circle(x, y, size, stroke=1, fill=1)
        else:
            vertices = {'s': [(-1,-1), (-1,1), (1,1), (1,-1)],
                        'd': [(0,1.36), (1.04,0), (0,-1.36), (-1.04,0)],
                        '^': [(0,1.32), (1.18,-0.83), (-1.18,-0.83)]}[symbol]
            p = c.beginPath()
            for i, (u, v) in enumerate(vertices):
                (p.lineTo if i else p.moveTo)(x + size * u, y + size * v)
            p.close()
            c.drawPath(p, fill=1, stroke=1)

    def legend(self, x, y, entries):
        for j, (name, symbol, colour, fill) in enumerate(entries):
            yy = y + j * 11
            if symbol in ('range', 'line', 'dots', 'trace'):
                width = {'range': 2.7, 'line': 1.2, 'dots': 1, 'trace': 1.1}[symbol]
                dash = {'dots': DOTTED, 'trace': (4, 2.5)}.get(symbol)
                self.line(x-7, yy, x+7, yy, colour, width, dash)
            if symbol not in ('range', 'line', 'dots'):
                self.mark(x, yy, 'o' if symbol == 'trace' else symbol, colour, 2, fill)
            self.label(x+10, yy, name, 'left')

    def plot(self, index, xticks, xlabels, xrange, yticks, yrange, xlabel, ylabel, logy=False):
        left, top = 49 + (index % 2) * 255, 21 + 185 * (index // 2)
        right, bottom = left + 193, top + 124
        def x(value):
            return left + (value - xrange[0]) * (right - left) / (xrange[1] - xrange[0])
        trans = log if logy else float
        def y(value):
            q = (trans(value) - trans(yrange[0])) / (trans(yrange[1]) - trans(yrange[0]))
            return bottom - q * (bottom - top)
        self.label(left-46, top-11, '(' + chr(97+index) + ')', 'left', True)
        for val in yticks:
            yy = y(val)
            self.line(left, yy, right, yy, GRID, 0.58, (0.8, 1.4))
            self.line(left-3.6, yy, left, yy)
            self.label(left-6, yy, f'{val:g}', 'right')
        for val, name in zip(xticks, xlabels):
            self.line(x(val), bottom, x(val), bottom+4)
            self.label(x(val), bottom+11.7, name)
        self.line(left, top, left, bottom)
        self.line(left, bottom, right, bottom)
        self.label(0.5*(left+right), bottom+24.5, xlabel)
        self.label(left-36, 0.5*(top+bottom), ylabel, angle=90)
        return left, top, x, y

    def draw(self):
        data = table('comparisons/support_bounds')
        identity = [(z['dlc'], float(z['extraHullMPa']), float(z['extraBendingMPa'])) for z in data]
        rows = dict(zip(identity, data))
        assert len(data) == len(rows)
        labels = ['1.2', '2.4a', '2.4b', '2.4c', '3.1', '4.1', '6.4']
        codes = [(i, rows['dlc'+s, 0., 0.]) for i,s in enumerate(labels)]
        def unity(x, y):
            self.line(x, y(1.), x+193, y(1.), GREY, 1., DOTTED)
        def guide(x, y):
            self.legend(x+2, y-11, [('Bolt 04','o',BLUE,False)])
            self.legend(x+59, y-11, [('Other main bolts','s',ORANGE,True)])
            self.legend(x+149, y-11, [('Unity','dots',GREY,False)])
        def traces(left, top, x, y, records):
            guide(left, top)
            unity(left,y)
            for key, marker, col, fill in [('M04ratio','o',BLUE,False),
                                            ('otherRatio','s',ORANGE,True)]:
                xy = [(x(t),y(float(z[key]))) for t,z in records]
                assert all(left < xp < left+193 and top < yp < top+124 for xp,yp in xy)
                for a,b in zip(xy,xy[1:]):
                    self.line(*a,*b,col,1.05,None if fill else (3.7,1.8))
                for xp,yp in xy:
                    self.mark(xp,yp,marker,col,1.85,fill)
        abscissa = (list(range(7)), labels, (-.55, 6.55))
        left, top, x, y = self.plot(0, *abscissa, [0,15,30,45,60], (-3.,69.),
                                    'Design load case', 'Samples outside fit domain (%)')
        self.legend(left+6, top-11, [('Load hull','d',GREEN,False)])
        self.legend(left+97, top-11, [('Bending range','^',PURPLE,True)])
        for i, r in codes:
            for key, off, shape, col, fill in [('outsideHull',-.14,'d',GREEN,False),
                                                ('outsideBending',.14,'^',PURPLE,True)]:
                val = 100.*int(r[key])/int(r['samples'])
                self.line(x(i+off), y(0), x(i+off), y(val), col, 1.25)
                self.mark(x(i+off),y(val),shape,col,2.12,fill)
        left, top, x, y = self.plot(1, *abscissa, [.01,.1,1.], (.0048,5.), 'Design load case',
                                    'Damage ratio bound', logy=True)
        guide(left, top)
        unity(left,y)
        for i,r in codes:
            self.mark(x(i-.12), y(float(r['M04ratio'])), 'o',BLUE,2.15,False)
            self.mark(x(i+.12), y(float(r['otherRatio'])), 's',ORANGE,2.15,True)
        left, top, x, y = self.plot(2, [0,.5,1,1.5,2,2.5,3], ['0','0.5','1','1.5','2','2.5','3'],
                                    (-.1,3.1), [0,.5,1.,1.5,2.,2.5,3.], (-.05,3.1),
                                    'Extra error outside load hull (MPa)', 'Damage ratio bound')
        traces(left,top,x,y,[(i/4, rows['All',i/4,6.6]) for i in range(13)])
        left, top, x, y = self.plot(3, [0,2,4,6,8,10,12], ['0','2','4','6','8','10','12'],
                                    (-.4,12.4), [0,.25,.5,.75,1.,1.25], (-.02,1.36),
                                    'Extra error beyond bending range (MPa)', 'Damage ratio bound')
        traces(left,top,x,y,[(i, rows['All',1.,float(i)]) for i in range(13)])
        self.pdf.showPage()
        self.pdf.save()
        return self.stream.getvalue()



def make_emf(svg, target):
    units = 36
    records, handles = [], {}
    bounds = pack('<4i', 0, 0, WIDTH*units-1, HEIGHT*units-1)
    frame = pack('<4i', 0, 0, round(WIDTH*2540/72), round(HEIGHT*2540/72))

    def emit(kind, body=b''):
        records.append(pack('<2I', kind, len(body)+8) + body)

    def select(kind, color, width):
        rgb = int.from_bytes(bytes.fromhex(color[1:]), 'little')
        key = kind, rgb, width
        if key not in handles:
            handle = len(handles) + 1
            handles[key] = handle
            if kind == 64:
                emit(95, pack('<10I', handle,56,0,56,0,0x10200,width,0,rgb,0) + pack('<2I',0,0))
            else:
                emit(39, pack('<4I', handle,0,rgb,0))
        emit(37, pack('<I', handles[key]))

    def geometry(data, transform):
        a,b,c,d,e,f = map(float, re.split('[, ]+', transform[7:-1]))
        def point(x,y):
            return pack('<ii', round(units*(a*x+c*y+e)), round(units*(b*x+d*y+f)))
        tokens = re.findall(r'[A-Za-z]|-?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?', data)
        i = 0
        while i < len(tokens):
            if tokens[i].isalpha():
                op = tokens[i]
                i += 1
            if op == 'Z':
                emit(61)
                continue
            if op in ('M','L'):
                x,y = float(tokens[i]), float(tokens[i+1])
                i += 2
                emit(27 if op == 'M' else 54, point(x,y))
                op = 'L'
            elif op == 'C':
                v = list(map(float, tokens[i:i+6]))
                i += 6
                x,y = v[4],v[5]
                emit(5, bounds + pack('<I',3) + point(*v[:2]) + point(*v[2:4]) + point(x,y))
            elif op in ('H','V'):
                if op == 'H':
                    x = float(tokens[i])
                else:
                    y = float(tokens[i])
                i += 1
                emit(54, point(x,y))
            else:
                raise ValueError('Unrecognized path command ' + op)

    root = ElementTree.fromstring(svg)
    outlines = {el.get('id'): el.get('d') for el in root.iter() if el.get('id')}
    emit(19, pack('<I',2))
    for node in root:
        tag = node.tag.split('}')[-1]
        if tag == 'defs':
            continue
        if tag == 'use':
            path = outlines[node.get('{http://www.w3.org/1999/xlink}href')[1:]]
        elif tag == 'path':
            path = node.get('d')
        else:
            raise ValueError('Unrecognized vector element ' + tag)
        if not path:
            continue
        kind = 64 if node.get('stroke') else 62
        select(kind, node.get('stroke') or node.get('fill','#000000'),
               round(float(node.get('stroke-width','0'))*units))
        emit(59)
        geometry(path, node.get('transform','matrix(1,0,0,1,0,0)'))
        emit(60)
        emit(kind, bounds)
    emit(14, pack('<3I',0,16,20))
    body = b''.join(records)
    header = pack('<II',1,108) + bounds + frame
    header += pack('<4I2H3I', 0x464D4520,65536,108+len(body),len(records)+1,len(handles)+1,0,0,0,0)
    header += pack('<9I',720*units,720*units,254,254,0,0,0,254000,254000)
    assert len(header) == 108
    target.write_bytes(header + body)


def output(destination):
    destination.mkdir(exist_ok=True, parents=True)
    base = destination / 'Figure_S27'
    with pymupdf.open(stream=Plot().draw(), filetype='pdf') as doc:
        doc.set_metadata({})
        doc.save(base.with_suffix('.pdf'), garbage=4, deflate=True)
        page = doc[0]
        svg = page.get_svg_image(text_as_path=False)
        svg = re.sub(r' (width|height)="([\d.]+)"', r' \1="\2pt"', svg, count=2)
        svg = re.sub(r'font-family="TimesNewRomanPS(?:MT)?"', 'font-family="Times New Roman"', svg)
        base.with_suffix('.svg').write_text(svg, encoding='utf-8')
        make_emf(page.get_svg_image(text_as_path=True), base.with_suffix('.emf'))


if __name__ == '__main__':
    output(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / 'Figures')


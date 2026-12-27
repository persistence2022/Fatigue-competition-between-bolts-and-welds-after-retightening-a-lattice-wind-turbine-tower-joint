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
WIDTH, HEIGHT = 510, 365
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
            self.label(left-6, yy, f'{val:g}'.replace('-', '−'), 'right')
        for val, name in zip(xticks, xlabels):
            self.line(x(val), bottom, x(val), bottom+4)
            parts = str(name).split('\n')
            for line, content in enumerate(parts):
                self.label(x(val), bottom+11.5+line*9., content)
        self.line(left, top, left, bottom)
        self.line(left, bottom, right, bottom)
        self.label(0.5*(left+right), bottom+25, xlabel)
        self.label(left-34, 0.5*(top+bottom), ylabel, angle=90)
        return left, top, x, y

    def interval(self, xx, y, limits, symbol, colour, solid, cap=2.6, size=2.1):
        lo, hi = limits
        self.line(xx, y(lo), xx, y(hi), colour, 1.25)
        for yy in (y(lo), y(hi)):
            self.line(xx-cap, yy, xx+cap, yy, colour, 1.05)
        self.mark(xx, y((lo+hi)/2), symbol, colour, size, solid)

    def draw(self):
        errors = ('base', 'extended', 'pooledPositive', 'trainingPositive', 'bothSides')
        labels = ['Base', 'Ext.', 'Pool', 'Train', 'Tails']
        ratios = {(r['group'], r['scenario'], r['method']): r
                  for r in table('comparisons/allocation_extrema')
                  if r['records'] == 'all' and r['divisions'] == '32'}
        scales = {(r['group']): r for r in table('comparisons/case_weight')
                  if r['allocation'] == 'permuted' and r['scenario'] == 'extended'
                  and r['divisions'] == '32' and r['method'] == 'Upper'}
        for i, g in enumerate(['M04', 'other']):
            left, top, x, y = self.plot(i, range(5), labels, (-.52, 4.52),
                                        [.01, .03, .1, .3, 1, 3], (.005, 4.6),
                                        'Stress allowance', 'Damage ratio (log scale)', True)
            self.legend(left+6, top-11, [('Given', 'o', BLUE, False)])
            self.legend(left+65, top-11, [('Worst', 's', ORANGE, True)])
            self.legend(left+125, top-11, [('Rank only', '^', GREY, False)])
            self.line(left, y(1.), left+193, y(1.), GREY, 1., DOTTED)
            for j, case in enumerate(errors):
                both = ratios[g, case, 'Upper']
                rank = ratios[g, case, 'Rank']
                marks = [(float(both['ratio']), 'o', BLUE, False),
                         (float(both['permuted']), 's', ORANGE, True),
                         (float(rank['permuted']), '^', GREY, False)]
                assert marks[0][0] <= marks[1][0] + 1.e-11 and marks[1][0] <= marks[2][0] + 1.e-11
                for n, (value, symbol, colour, solid) in enumerate(marks):
                    assert .005 < value < 4.6
                    self.mark(x(j)+(n-1)*7.6, y(value), symbol, colour, 2.55, solid)
        ticks = [0, 4, 8, 12, 16]
        left, top, x, y = self.plot(2, ticks, ticks, (0, 16.65), [-2, -1, 0, 1, 2], (-2.15, 2.15),
                                    'DLC 1.2 weight retained (%)', 'Excess damage (‰)')
        self.legend(left+17, top-11, [('Bolt 04', 'o', BLUE, False)])
        self.legend(left+99, top-11, [('Other main bolts', 's', GREEN, True)])
        self.line(left, y(0), left+193, y(0), GREY, 1., DOTTED)
        for g, m, col, fill in [('M04', 'o', BLUE, False), ('other', 's', GREEN, True)]:
            a = 1000 * float(scales[g]['gap12'])
            b = 1000 * float(scales[g]['gapRest'])
            root = 100 * float(scales[g]['multiplierAtEquality'])
            assert abs(a*root/100+b)<1.e-9
            self.line(x(0), y(b), x(16), y(b+.16*a), col, 1.05, (4,2) if fill else None)
            self.line(x(root), y(0), x(root), y(-2.15), col, .72, DOTTED)
            for value in [4., root, 16.]:
                self.mark(x(value), y(b + a*value/100.), m, col, 2.35, fill)
        paths = [r for r in table('comparisons/path_bounds') if r['group']=='all' and float(r['errorMPa']) == .01]
        labels = ['1.2', '2.4a', '2.4b', '2.4c', '3.1', '4.1', '6.4']
        left, top, x, y = self.plot(3, range(7), labels, (-.55, 6.55), [0,1,2,3,4,5], (0, 5.75),
                                    'Design load case', 'Later damage ratio (%)')
        self.legend(left+22, top-11, [('Window', 'o', BLUE, False)])
        self.legend(left+121, top-11, [('Cyclic', '^', PURPLE, True)])
        for j in range(7):
            for count, dx, marker, col, fill in [('window', -3.9, 'o', BLUE, False),
                                                  ('cyclic', 3.9, '^', PURPLE, True)]:
                z = [float(r['post']) for r in paths if r['case'] == 'D'+str(j+1) and r['count'] == count]
                val = 100 * max(z)
                assert len(z)==2 and 0 < val < 5.75
                self.line(x(j)+dx, y(0), x(j)+dx, y(val), col, .87)
                self.mark(x(j)+dx, y(val), marker, col, 2.35, fill)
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
    base = destination / 'Figure_12'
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


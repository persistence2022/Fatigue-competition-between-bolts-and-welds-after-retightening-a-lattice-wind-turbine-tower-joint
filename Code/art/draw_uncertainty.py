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
WIDTH, HEIGHT = 510, 180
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

    def draw(self):
        cases = table('comparisons/threshold_example')
        points = [[int(float(r['s' + str(i)])) for i in range(4)] for r in cases]
        centres = [(max(v) + min(v)) / 2 for v in zip(*points)]
        mean = sum(centres) / 4
        far = [max(v, key=lambda t: abs(t - mean)) for v in zip(*points)]
        peak = max(float(r['excess']) for r in cases)
        optimum = max(v for r, v in zip(cases, points) if float(r['excess']) == peak)
        assert far == [-1, 0, 4, 3] and optimum == [-1, 2, 4, 1]
        _, _, x, y = self.plot(0, range(4), range(4), (-.18, 3.18), range(-1, 5),
                               (-1.4, 4.42), 'Sample index', 'Stress (MPa)')
        for j, col in enumerate(zip(*points)):
            for u in (max(col), min(col)):
                self.line(x(j) - 5, y(u), x(j) + 5, y(u), LIGHT, 1.2)
            self.line(x(j), y(min(col)), x(j), y(max(col)), LIGHT, 1.45)
        for seq, dx, color, dash, symbol, fill in [
                (far, 0., GREY, (3., 1.7), 'o', False),
                (optimum, 0., GREEN, None, 's', True)]:
            for j in range(3):
                self.line(x(j + dx), y(seq[j]), x(j + 1 + dx), y(seq[j+1]), color, 1.1, dash)
            for j, val in enumerate(seq):
                size = (1.47 if fill else 3.24) if far[j] == optimum[j] else 2.2
                self.mark(x(j + dx), y(val), symbol, color, size, fill)
        self.legend(65, 32, [('Farthest from mean', 'o', GREY, False),
                             ('Maximum excess', 's', GREEN, True)])
        _, _, x, y = self.plot(1, (6.6, 10, 13, 16, 19, 22), ('6.6', 10, 13, 16, 19, 22),
                               (6.1, 22.6), [0, 1, 2, 3], (0., 3.16),
                               'Extra allowance (MPa)', 'Damage upper bound')
        self.line(x(6.1), y(1.), x(22.6), y(1.), GREY, .94, DOTTED)
        data = table('comparisons/positive_bending')
        brackets = table('comparisons/screen_crossing')
        for r in brackets:
            if r['divisions'] == '32':
                v = .5 * (float(r['lowMPa']) + float(r['highMPa']))
                self.line(x(v), y(0.), x(v), y(1.), PURPLE if float(r['weightRadius']) else ORANGE, .78, DOTTED)
        for kind, radius, col, sym, solid, dash in [
                ('archived', 0., BLUE, 'o', False, None),
                ('permuted', 0., ORANGE, 's', True, (3.6, 1.6)),
                ('permuted', .25, PURPLE, '^', False, (6.5, 2.1))]:
            pairs = [(float(r['extraMPa']), float(r['complete'])) for r in data
                     if r['divisions'] == '32' and r['allocation'] == kind
                     and float(r['weightRadius']) == radius]
            if kind == 'permuted':
                r, = [row for row in brackets if row['divisions'] == '32'
                      and float(row['weightRadius']) == radius]
                v = .5 * (float(r['lowMPa']) + float(r['highMPa']))
                pairs.append((v, 1.))

            for (u, a), (v, b) in zip(sorted(pairs), sorted(pairs)[1:]):
                self.line(x(u), y(a), x(v), y(b), col, 1.1, dash)
            for u, a in pairs:
                if u in (6.6, 11., 13., 15., 17., 19., 20.5, 22.):
                    self.mark(x(u), y(a), sym, col, 2.2, solid)
        self.legend(320, 33, [('Given', 'o', BLUE, False), ('Worst', 's', ORANGE, True),
                              ('Worst with ±25%', '^', PURPLE, False)])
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
    base = destination / 'Figure_10'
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


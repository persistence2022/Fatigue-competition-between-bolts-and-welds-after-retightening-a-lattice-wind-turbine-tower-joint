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
WIDTH, HEIGHT = 510, 563
INK, LIGHT, GRID = '#242E3D', '#9BB1C6', '#D5E1E9'
BLUE, ORANGE, PURPLE, GREEN = '#0072B2', '#D55E00', '#7851A9', '#00866B'
GREY, WHITE = '#566678', '#FFFFFF'
DOTTED = (1.0, 1.2)


def table(filename):
    with (ROOT / 'Derived' / (filename + '.csv')).open(encoding='utf-8-sig', newline='') as source:
        return list(csv.DictReader(source))


def data():
    dlc = [r['dlc'] for r in table('engineering/span_summary')]
    cases = ['D' + str(i) for i in range(1, 8)]
    trace = [r for r in table('engineering/window_samples') if r['dlc'] == dlc[0]]
    ranges = table('engineering/window_comparisons')
    limits = table('engineering/window_limits')
    envelope = table('extremes/registration_independent')
    charges = table('extremes/peak_charges')
    actions = table('comparisons/four_actions')
    assert len(trace) == 81 and sum(int(r['use17']) for r in trace) == 17
    assert dlc == ['dlc1.2', 'dlc2.4a', 'dlc2.4b', 'dlc2.4c', 'dlc3.1', 'dlc4.1', 'dlc6.4']
    alone, = [float(r['adjBlocks']) for r in charges if r['case'] == 'full']
    reduction, loss, bounds = {}, {}, {}
    for case, name in zip(cases, dlc):
        def selected(r):
            return (r['case'] == case and r['dlc'] == name and
                    r['view'] == 'normal' and r['knots'] == '17')
        group = {r['group']: -100 * float(r['rel']) for r in ranges if selected(r)}
        six = [group[k] for k in ['03', '04', '05', '19', '20', '21']]
        reduction[case] = min(six), max(six), group['04'], group['adjusted'], group['main']
        assert min(reduction[case]) > 0
        b, = [r for r in envelope if r['case'] == case and r['mode'] == 'quantized'
              and r['prior'] == 'open' and r['view'] == 'normal']
        aligned, = [float(r['loss']) for r in limits if selected(r)]
        loss[case] = float(b['lossLo']), float(b['lossHi']), aligned
        assert loss[case][0] <= aligned <= loss[case][1]
        for view in ['normal', 'sector']:
            r, = [r for r in actions if r['count'] == 'window' and r['case'] == case
                  and r['view'] == view and r['mesh'] == 'reference' and r['scale'] == 'absolute'
                  and float(r['errorMPa']) == 0.01 and int(r['nLo']) == int(r['nHi']) == 44521]
            for pair in ['RH', 'CH', 'VH', 'CV']:
                lo, hi = float(r[pair + 'lo']), float(r[pair + 'hi'])
                assert 0 < lo <= hi
                assert abs(lo - float(r[pair[0] + 'lo']) / float(r[pair[1] + 'hi'])) < 1e-10
                assert abs(hi - float(r[pair[0] + 'hi']) / float(r[pair[1] + 'lo'])) < 1e-10
                bounds[case, view, pair] = lo, hi
    return cases, [s[3:] for s in dlc], trace, reduction, loss, alone, bounds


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
        left, top = 49 + (index % 2) * 255, 24 + 187 * (index // 2)
        right, bottom = left + 193, top + 124
        def x(value):
            return left + (value - xrange[0]) * (right - left) / (xrange[1] - xrange[0])
        trans = log if logy else float
        def y(value):
            q = (trans(value) - trans(yrange[0])) / (trans(yrange[1]) - trans(yrange[0]))
            return bottom - q * (bottom - top)
        self.label(left-46, top-10, '(' + chr(97+index) + ')', 'left', True)
        for val in yticks:
            yy = y(val)
            self.line(left, yy, right, yy, GRID, 0.58, (0.8, 1.4))
            self.line(left-3.6, yy, left, yy)
            self.label(left-6, yy, f'{val:.3f}' if index == 5 else f'{val:g}', 'right')
        for val, name in zip(xticks, xlabels):
            self.line(x(val), bottom, x(val), bottom+4)
            self.label(x(val), bottom+11.7, name)
        self.line(left, top, left, bottom)
        self.line(left, bottom, right, bottom)
        self.label(0.5*(left+right), bottom+24.5, xlabel)
        self.label(left-(40 if index == 5 else 31), 0.5*(top+bottom), ylabel, angle=90)
        return left, top, x, y

    def interval(self, xx, y, limits, symbol, colour, solid, cap=2.6, size=2.1):
        lo, hi = limits
        self.line(xx, y(lo), xx, y(hi), colour, 1.25)
        for yy in (y(lo), y(hi)):
            self.line(xx-cap, yy, xx+cap, yy, colour, 1.05)
        self.mark(xx, y((lo+hi)/2), symbol, colour, size, solid)

    def draw(self):
        cases, names, trace, reduction, loss, alone, bounds = data()
        dlc = range(1, 8), names, (0.44, 7.56)
        tick = [40, 60, 80, 100, 120]
        left, top, x, y = self.plot(0, tick, tick, (34,130), [-2,-1,0,1,2], (-2.96,2.98),
                                    'Bending moment (MN m)', 'Torque (MN m)')
        pts = [(x(float(r['My_kNm']) / 1000), y(float(r['Mz_kNm']) / 1000)) for r in trace]
        knots = [xy for xy, r in zip(pts, trace) if r['use17'] == '1']
        for a, b in zip(pts, pts[1:]):
            self.line(*a, *b, GREY, 1.15)
        for a, b in zip(knots, knots[1:]):
            self.line(*a, *b, BLUE, 1.15, (4, 2.5))
        for a in knots:
            self.mark(*a, 'o', BLUE, 2)
        self.mark(*pts[0], 's', ORANGE, 2, True)
        self.legend(left+15, top+11, [('81 samples','line',GREY,False), ('17 knots','trace',BLUE,False),
                                      ('Start','s',ORANGE,True)])
        left, top, x, y = self.plot(1, *dlc, [0.02,.05,.1,.2,.5,1,2,5,10,20], (.011,45),
                                    'Design load case', 'Peak range reduction (%)', True)
        for i, case in enumerate(cases, 1):
            lo, hi, bolt, six, all_bolts = reduction[case]
            self.line(x(i), y(lo), x(i), y(hi), LIGHT, 2.7)
            self.mark(x(i-.11), y(bolt), 'o', BLUE, 2.2)
            self.mark(x(i+.11), y(six), 's', PURPLE, 1.95)
            self.mark(x(i), y(all_bolts), 'd', GREEN, 2.15)
        self.legend(left+136, top+36, [('Six bolts','range',LIGHT,False), ('Bolt 04','o',BLUE,False),
                                       ('Peak of six','s',PURPLE,False), ('Peak of 24','d',GREEN,False)])
        left, top, x, y = self.plot(2, *dlc, [2.6,2.7,2.8,2.9], (2.55,2.94),
                                    'Design load case', 'Loss in prior capacity (blocks)')
        self.line(left, y(alone), left+193, y(alone), GREY, 1, DOTTED)
        for i, case in enumerate(cases, 1):
            lo, hi, aligned = loss[case]
            self.line(x(i), y(lo), x(i), y(hi), LIGHT, 2.7)
            self.mark(x(i), y(aligned), 's', PURPLE, 1.95)
        self.legend(left+109, top+11, [('Any alignment','range',LIGHT,False),
                                       ('Aligned','s',PURPLE,False), ('Adjustment alone','dots',GREY,False)])
        for index, pair1, pair2, style in [(3,'RH','CH',('s',ORANGE,True)), (4,'VH','CV',('^',PURPLE,True))]:
            ticks, span = ([.25,.5,1,2,4], (.18,7.8)) if index == 3 else ([1,1.5,2,3,4,5], (.82,6))
            left, top, x, y = self.plot(index, *dlc, ticks, span, 'Design load case', 'Horizon ratio', True)
            self.line(left, y(1), left+193, y(1), GREY, 1, DOTTED)
            for i, case in enumerate(cases, 1):
                self.interval(x(i-.145), y, bounds[case, 'normal', pair1], *style)
                self.interval(x(i+.145), y, bounds[case, 'normal', pair2], 'd', GREEN, False)
            self.legend(left+149, top+11, [('/'.join(pair1),*style),('/'.join(pair2),'d',GREEN,False),
                                           ('Unity','dots',GREY,False)])
        left, top, x, y = self.plot(5, [1,2], ['Normal','Sector'], (.5,2.5),
                                    [.997,.998,.999,1.,1.001], (.9968,1.00155),
                                    'DLC 2.4a stress measure', 'Horizon ratio C/V')
        self.line(left, y(1), left+193, y(1), GREY, 1, DOTTED)
        for i, view in enumerate(['normal', 'sector'], 1):
            limits = bounds['D2', view, 'CV']
            self.interval(x(i), y, limits, 'd', GREEN, False, cap=7, size=2.7)
            for val in limits:
                self.label(x(i)+10, y(val), f'{val:.5f}', 'left')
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
    base = destination / 'Figure_11'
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


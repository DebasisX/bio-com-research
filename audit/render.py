"""Render the self-contained Markdown report with a print layout and live links."""
from html import escape
from pathlib import Path
import re

import matplotlib
matplotlib.use('Agg')
from matplotlib.font_manager import FontProperties
from matplotlib.mathtext import MathTextParser
from reportlab.lib import colors
from reportlab.lib.enums import TA_RIGHT, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph, Table, TableStyle

ROOT = Path(__file__).resolve().parents[1]
REPO = 'https://github.com/DebasisX/bio-com-research/'
FONT = Path(matplotlib.get_data_path())/'fonts/ttf'
W,H = A4
MARGIN = 46
WIDTH = W-2*MARGIN
INK, BODY, TEAL, GREY = '#153149','#243D52','#00736B','#48637B'
RULE, TINT = '#CDDCE1','#F1F6F7'
C = colors.HexColor


def fonts():
    for name,src in [('Heading','DejaVuSans-Bold'),('Text','DejaVuSans'),
                     ('Book','DejaVuSerif'),('Strong','DejaVuSerif-Bold'),
                     ('Mono','DejaVuSansMono')]:
        pdfmetrics.registerFont(TTFont(name,str(FONT/(src+'.ttf'))))
    pdfmetrics.registerFontFamily('Book',normal='Book',bold='Strong')
    pdfmetrics.registerFontFamily('Text',normal='Text',bold='Heading')


def url(path):
    if path.startswith('https://'):
        return path
    assert (ROOT/path).exists(), path
    action = 'tree' if (ROOT/path).is_dir() else 'blob'
    return REPO+action+'/main/'+path


def inline_math(match):
    t = match[1]
    for a,b in [(r'\sqrt{r}','√r'), (r'\lambda','λ'), (r'\alpha','α'), (r'\pi','π'),
                (r'\langle ','⟨'), (r'\rangle','⟩'), (r'\min','min'), ('-','−')]:
        t=t.replace(a,b)
    t=re.sub(r'_(\w)',r'<sub rise="2.2" size="8">\1</sub>',t)
    t=re.sub(r'\^\{([^}]+)\}',r'<super>\1</super>',t)
    t=re.sub(r'\^(\w)',r'<super>\1</super>',t)
    return '<nobr>'+t+'</nobr>'


def markup(source):
    s=escape(source,quote=False)
    def link(m):
        return f'<link href="{url(m[2])}" color="{TEAL}"><u>{m[1]}</u></link>'
    s=re.sub(r'\[([^]]+)\]\(([^)]+)\)',link,s)
    s=re.sub(r'\*\*(.+?)\*\*',r'<b>\1</b>',s)
    s=re.sub(r'`([^`]+)`',r'<font name="Mono">\1</font>',s)
    return re.sub(r'\$([^$]+)\$',inline_math,s)


def para(text,font,size,color,leading=1.43,align=TA_LEFT):
    return Paragraph(markup(text),ParagraphStyle('body',fontName=font,fontSize=size,
                     leading=size*leading,textColor=C(color),alignment=align,
                     splitLongWords=False))


def table(block,scale):
    lines = [[v.strip() for v in row.strip('|').split('|')] for row in block.splitlines()]
    spec = lines.pop(1)
    assert all(len(row)==len(spec) for row in lines)
    fs = (8.8 if len(spec)<5 else 8.25)*scale
    dims=[]
    for col in zip(*lines):
        widths = []
        for i,s in enumerate(col):
            txt = re.sub(r'\[([^]]+)\]\([^)]+\)',r'\1',s)
            widths.append(pdfmetrics.stringWidth(txt, 'Text' if i else 'Heading',fs))
        dims.append(max(widths)+18)
    if sum(dims) < WIDTH:
        dims[0] += (WIDTH-sum(dims))*.45
    dims = [w*WIDTH/sum(dims) for w in dims]
    parts=[]
    for i,row in enumerate(lines):
        parts.append([para(s,'Text' if i else 'Heading',fs,BODY if i else '#FFFFFF',1.24,
                        TA_RIGHT if spec[j].endswith(':') else TA_LEFT)
                      for j,s in enumerate(row)])
    tab=Table(parts,colWidths=dims)
    tab.setStyle(TableStyle([
        ('BACKGROUND',(0,0),(-1,0),C(INK)),
        ('ROWBACKGROUNDS',(0,1),(-1,-1),[C(TINT),colors.white]),
        ('VALIGN',(0,0),(-1,-1),'MIDDLE'),
        ('LEFTPADDING',(0,0),(-1,-1),7),('RIGHTPADDING',(0,0),(-1,-1),7),
        ('TOPPADDING',(0,0),(-1,-1),5*scale),('BOTTOMPADDING',(0,0),(-1,-1),5*scale),
        ('LINEBELOW',(0,-1),(-1,-1),.6,C(RULE))]))
    return tab


class Equation:
    """Draw scalable STIX glyphs and expose the source expression to PDF readers."""
    parser = MathTextParser('path')

    def __init__(self,block):
        self.source = block.strip('$').strip().replace('\n',' ')
        self.box = self.parser.parse('$'+self.source+'$',dpi=72,
                                     prop=FontProperties(size=16,math_fontfamily='stix'))
        if self.box.width > WIDTH:
            raise ValueError('equation exceeds the text width')
        for face,_,_,_,_ in self.box.glyphs:
            if face.postscript_name not in pdfmetrics.getRegisteredFontNames():
                pdfmetrics.registerFont(TTFont(face.postscript_name,face.fname))

    def wrap(self,width,height):
        return width,self.box.height+8

    def drawOn(self,p,x,y):
        p.saveState()
        p.translate(x+(WIDTH-self.box.width)/2,y+4+self.box.depth)
        p.setFillColor(C(INK))
        # preserve subscripts, fractions and grouping when copying the equation
        alt = ('\ufeff'+self.source).encode('utf-16-be').hex()
        p.addLiteral('/Span << /ActualText <'+alt+'> >> BDC')
        for face,size,code,dx,dy in self.box.glyphs:
            p.setFont(face.postscript_name,size)
            p.drawString(float(dx),float(dy),chr(code))
        for rect in self.box.rects:
            p.rect(*map(float,rect),stroke=0,fill=1)
        p.addLiteral('EMC')
        p.restoreState()


class Figure:
    def __init__(self,block):
        self.image=ImageReader(str(ROOT/block.split('](')[-1].rstrip(')')))
        w,h=self.image.getSize()
        self.height=h*WIDTH/w

    def wrap(self,width,height):
        return width,self.height+6

    def drawOn(self,p,x,y):
        p.drawImage(self.image,x,y+3,WIDTH,self.height,mask='auto')


def layout(text,page,scale,figs):
    items=[]
    total=0
    for i,block in enumerate(text.strip().split('\n\n')):
        before,after=0,9*scale
        if block.startswith('# '):
            obj=para(block[2:],'Heading',26*scale,INK,1.16)
        elif page==1 and i in (1,2):
            obj=para(block.strip('*'),'Heading' if i==1 else 'Text',
                     (11.7 if i==1 else 9)*scale,TEAL if i==1 else GREY,1.32)
        elif block.startswith('## ') and not i:
            obj=para(block[3:],'Heading',18*scale,INK,1.2)
            after=15*scale
        elif block.startswith(('## ','### ')):
            obj=para(block.lstrip('# '),'Heading',12.3*scale,TEAL,1.27)
            before,after=4*scale,6*scale
        elif block.startswith('|'):
            obj=table(block,scale)
            after=12*scale
        elif block.startswith(('$$','![')):
            if block not in figs:
                figs[block]=Equation(block) if block.startswith('$$') else Figure(block)
            obj=figs[block]
        elif block.startswith('['):
            obj=para(block,'Text',8.8*scale,TEAL,1.45)
        else:
            obj=para(block,'Book',10.25*scale,BODY,1.43)
        height=obj.wrap(WIDTH,H)[1]
        total+=before+height
        items.append((obj,total))
        total+=after
    return items,total-after


def render():
    fonts()
    pages=(ROOT/'REPORT.md').read_text().strip().split('<!-- page -->')
    out=canvas.Canvas(str(ROOT/'REPORT.pdf'),pagesize=A4,invariant=1,pageCompression=1)
    out.setTitle('Ancestral reconstruction from related copies')
    out.setAuthor('DebasisX/bio-com-research')
    out.setSubject('Exact limits, compressed inference and selective prediction')
    figs={}
    for n,source in enumerate(pages,1):
        title=source.strip().splitlines()[0].lstrip('# ')
        key='page'+str(n)
        out.bookmarkPage(key)
        out.addOutlineEntry(title,key,level=0)
        out.setFillColor(C(TEAL))
        out.rect(MARGIN,H-38,16,6,stroke=0,fill=1)
        out.setFont('Heading',8.2)
        out.drawString(MARGIN+23,H-38,'BIO-COM RESEARCH')
        out.setFont('Text',8.1)
        out.setFillColor(C(GREY))
        out.drawRightString(W-MARGIN,H-38,'COMPUTATIONAL METHODS    /    DECEMBER 2026')
        out.setStrokeColor(C(RULE))
        out.setLineWidth(.6)
        for y in (H-49,44):
            out.line(MARGIN,y,W-MARGIN,y)
        out.setFont('Text',8.1)
        out.drawString(MARGIN,28,'DebasisX/bio-com-research    /    Technical report')
        out.linkURL(REPO,(MARGIN,22,MARGIN+180,40),relative=0)
        out.setFont('Heading',8.4)
        out.drawRightString(W-MARGIN,28,f'{n:02d}     /     {len(pages):02d}')
        for step in range(106,83,-1):
            items,size=layout(source,n,step/100,figs)
            if size<=H-122:
                break
        else:
            raise ValueError(f'page {n} exceeds available space')
        print(n,step,round(size),title)
        for obj,drop in items:
            obj.drawOn(out,MARGIN,H-65-drop)
        out.showPage()
    out.save()


if __name__=='__main__':
    render()

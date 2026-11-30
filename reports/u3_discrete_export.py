"""Relatórios prontos para entrega (PDF, HTML, ZIP) para U3L3 e U3L4.

As equações vêm diretamente da mesma sequência de etapas exibida no app.
Não é necessário LaTeX externo. Matrizes são renderizadas como tabelas alinhadas.
"""
from html import escape
from io import BytesIO
from functools import lru_cache
from zipfile import ZipFile, ZIP_DEFLATED
import base64
import math
import re

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_CENTER
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image, PageBreak

CSS="""
:root{color-scheme:light} *{box-sizing:border-box}
html,body{margin:0;background:#f4f7fb;color:#1e2b3e;font:15px/1.58 'Segoe UI',Arial,sans-serif}
main{max-width:1040px;margin:28px auto;background:white;border:1px solid #dce5f1;
     padding:46px 58px;box-shadow:0 12px 42px #11294a10;border-radius:12px}
header{border-bottom:3px solid #254873;padding-bottom:22px;margin-bottom:30px}
small,aside{color:#64738a} h1{font-size:26px;margin:8px 0} h2{font-size:21px;color:#193f6d;
margin:34px 0 13px;border-bottom:1px solid #dfe6f0;padding-bottom:8px}
h3{font-size:15px;margin:21px 0 8px;color:#264c7a}
.math{padding:6px 12px;margin:8px 0 15px;overflow-x:auto;background:#f6f9fd;border-radius:5px}
.note{color:#58697f}.success{border-left:3px solid #32855a;padding:5px 12px;background:#f3faf6}
.warning{border-left:3px solid #ce7935;padding:5px 12px;background:#fff8f0}
.details{color:#6d7b90;font-size:13px}figure{margin:14px auto 20px;max-width:440px;text-align:center}
figure img{max-width:100%;height:auto}footer{margin-top:30px;padding-top:15px;border-top:1px solid #e1e7ee;font-size:12px;color:#758198}
@media print{body{background:white}main{box-shadow:none;border:0;margin:0;padding:0;border-radius:0}
.math,figure{break-inside:avoid}h2,h3{break-after:avoid}}
"""


def pole_plot(pole_values,legend='Polos'):
    """Gráfico em bytes PNG, com círculo unitário; também funciona para sistemas instáveis."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    values=[complex(v) for v in pole_values]
    fig,ax=plt.subplots(figsize=(5.7,4.3),dpi=125)
    angle=[2*math.pi*i/240 for i in range(241)]
    ax.plot([math.cos(t) for t in angle],[math.sin(t) for t in angle],color='#8499ba',lw=1.3,ls='--',label='Círculo unitário')
    ax.axhline(0,lw=.75,color='#bac3d0');ax.axvline(0,lw=.75,color='#bac3d0')
    ax.scatter([x.real for x in values],[x.imag for x in values],s=65,color='#205b91',marker='x',linewidth=2.2,label=legend,zorder=4)
    for i,v in enumerate(values):
        ax.annotate(f'{v.real:.3g}{v.imag:+.3g}j' if abs(v.imag)>1e-8 else f'{v.real:.3g}',
                    (v.real,v.imag),xytext=(5,5+7*(i%2)),textcoords='offset points',fontsize=8)
    span=max(1.2,*(abs(p.real)+.2 for p in values),*(abs(p.imag)+.2 for p in values))
    ax.set(xlim=(-span,span),ylim=(-span,span),xlabel='Parte real',ylabel='Parte imaginária',title='Polos no plano z')
    ax.set_aspect('equal');ax.grid(alpha=.17);ax.legend(fontsize=8,loc='lower left')
    fig.tight_layout();buf=BytesIO();fig.savefig(buf,format='png',facecolor='white');plt.close(fig)
    return buf.getvalue()


def build_html(doc):
    label=escape(doc.list_label)
    pieces=['<!doctype html><html lang="pt-BR"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">',
            '<title>'+escape(doc.title)+'</title><style>'+CSS+'</style>',
            '<script>window.MathJax={tex:{displayMath:[["\\\\[","\\\\]"]]},svg:{fontCache:"global"}};</script>',
            '<script defer src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-svg.js"></script>',
            '</head><body><main><header><small>UFRN • DCA-3701 • Projeto de Sistemas de Controle</small><h1>'+label+' — '+escape(doc.title)+'</h1>',
            '<aside>Resolução reproduzível: fórmula → substituição → resultado → conferência | Apostila, capítulo 7, §§ 7.11–7.18.</aside></header>']
    for section in doc.sections:
        pieces.append('<section><h2>'+escape(section.title)+'</h2>')
        for step in section.steps:
            if step.kind=='heading': pieces.append('<h3>'+escape(step.value)+'</h3>')
            elif step.kind in ('math','detail_math'):
                pieces.append('<div class="math'+(' details' if step.kind=='detail_math' else '')+'">\\['+escape(step.value)+'\\]</div>')
            else:
                kind=step.kind if step.kind in ('note','warning','success') else 'note'
                pieces.append('<p class="'+kind+'">'+escape(step.value)+'</p>')
        if section.chart:
            image=base64.b64encode(pole_plot(section.chart)).decode('ascii')
            pieces.append('<figure><img alt="Polos no plano z e círculo unitário" src="data:image/png;base64,'+image+'"><figcaption>Distribuição dos polos no plano discreto.</figcaption></figure>')
        pieces.append('</section>')
    pieces.append('<footer>Relatório calculado simbolicamente; matrizes e polos conferidos conforme a metodologia da apostila.</footer></main></body></html>')
    return ''.join(pieces).encode('utf8')


def _register_font():
    for path in ['/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf','/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf']:
        import os
        if os.path.isfile(path):
            if 'U3ReportSans' not in pdfmetrics.getRegisteredFontNames():
                pdfmetrics.registerFont(TTFont('U3ReportSans',path))
            return 'U3ReportSans'
    return 'Helvetica'


def _plain(tex):
    """Fallback legível se MathText não suportar um comando do professor."""
    tex=tex.replace(r'\widehat G','G_hat').replace(r'\widehat H','H_hat').replace(r'\widehat K','K_hat')
    tex=tex.replace(r'\left[','').replace(r'\right]','').replace(r'\left(','').replace(r'\right)','')
    for before,after in [(r'\Delta','Delta'),(r'\lambda','lambda'),(r'\alpha','alpha'),(r'\beta','beta'),
                         (r'\operatorname{posto}','posto'),(r'\det','det'),(r'\quad','  '),
                         (r'\qquad','  '),(r'\cdot','*'),(r'\approx','~='),(r'\neq','!='),
                         (r'\mathrm',''),(r'\text',''),(r'\;',' '),(r'\,',' '),
                         (r'\lim','lim'),(r'\to','->'),(r'\infty','inf'),(r'\widehat',''),(r'\dots','...')]:
        tex=tex.replace(before,after)
    for _ in range(4):
        next_text=re.sub(r'\\frac\{([^{}]*)\}\{([^{}]*)\}',r'\1/\2',tex)
        if next_text==tex:break
        tex=next_text
    return re.sub(r'\\[a-zA-Z]+','',tex).replace('{','').replace('}','').replace('^','^').strip()


@lru_cache(maxsize=320)
def _math_image(tex):
    if len(tex)>260 or r'\begin{' in tex: return None
    try:
        from matplotlib.mathtext import math_to_image
        buf=BytesIO()
        math_to_image('$'+tex+'$',buf,dpi=160,format='png',color='#233b59')
        return buf.getvalue()
    except Exception:
        return None


def _matrix_items(tex,styles,font):
    pattern=re.compile(r'\\begin\{(?:matrix|bmatrix|pmatrix)\}(.*?)\\end\{(?:matrix|bmatrix|pmatrix)\}',re.S)
    matches=list(pattern.finditer(tex))
    if not matches:return []
    flow=[];pos=0
    for match in matches:
        prefix=_plain(tex[pos:match.start()]).strip(' ,()[]')
        if prefix:flow.append(Paragraph(escape(prefix),styles['math']))
        rows=[[_plain(x.strip()) for x in line.split('&')] for line in match.group(1).split(r'\\') if line.strip()]
        if rows:
            table=Table(rows,hAlign='LEFT',repeatRows=0)
            table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,-1),colors.HexColor('#eff5fc')),
                ('FONTSIZE',(0,0),(-1,-1),8.2),('FONTNAME',(0,0),(-1,-1),font),
                ('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5),
                ('LEFTPADDING',(0,0),(-1,-1),9),('RIGHTPADDING',(0,0),(-1,-1),9),
                ('ALIGN',(0,0),(-1,-1),'CENTER'),('LINEBEFORE',(0,0),(0,-1),.9,colors.HexColor('#6680a0')),
                ('LINEAFTER',(-1,0),(-1,-1),.9,colors.HexColor('#6680a0'))]))
            flow.extend([table,Spacer(1,4)])
        pos=match.end()
    suffix=_plain(tex[pos:]).strip(' ,')
    if suffix and suffix not in ('=',')'):
        flow.append(Paragraph(escape(suffix),styles['math']))
    return flow


def build_pdf(doc):
    font=_register_font();ss=getSampleStyleSheet()
    style={
        'title':ParagraphStyle('title_u3',parent=ss['Title'],fontName=font,fontSize=15,leading=20,spaceAfter=12,textColor=colors.HexColor('#173f6d')),
        'section':ParagraphStyle('section_u3',parent=ss['Heading2'],fontName=font,fontSize=11.5,leading=15,spaceBefore=15,spaceAfter=6,textColor=colors.HexColor('#254873')),
        'heading':ParagraphStyle('heading_u3',parent=ss['Heading3'],fontName=font,fontSize=10,leading=13,spaceBefore=8,spaceAfter=5),
        'body':ParagraphStyle('body_u3',parent=ss['BodyText'],fontName=font,fontSize=8.9,leading=12.5,spaceAfter=6),
        'math':ParagraphStyle('math_u3',parent=ss['BodyText'],fontName=font,fontSize=8,leading=11,spaceAfter=7,backColor=colors.HexColor('#f2f6fb'),wordWrap='CJK'),
        'tiny':ParagraphStyle('tiny_u3',parent=ss['BodyText'],fontName=font,fontSize=8,leading=11,textColor=colors.HexColor('#52657b')),
    }
    buf=BytesIO();page=SimpleDocTemplate(buf,pagesize=A4,topMargin=1.55*cm,bottomMargin=1.5*cm,
        leftMargin=1.65*cm,rightMargin=1.65*cm,title=f'{doc.list_label} - {doc.title}',author='Calculadora Sistemas de Controle')
    story=[Paragraph(escape(doc.list_label+' — '+doc.title),style['title']),
           Paragraph('UFRN · DCA-3701 · Projeto de Sistemas de Controle',style['tiny']),
           Paragraph('Resolução: fórmulas, cálculo intermediário, resultado e conferência. Apostila §§7.11–7.18.',style['tiny']),Spacer(1,10)]
    avail=A4[0]-3.3*cm-12
    for section in doc.sections:
        story.append(Paragraph(escape(section.title),style['section']))
        for step in section.steps:
            if step.kind=='heading':story.append(Paragraph(escape(step.value),style['heading']))
            elif step.kind in ('math','detail_math'):
                if r'\begin{' in step.value:story.extend(_matrix_items(step.value,style,font))
                else:
                    data=_math_image(step.value)
                    if data:
                        from PIL import Image as PIL
                        with PIL.open(BytesIO(data)) as img:w,height=img.size
                        natural=w*72/160
                        factor=min(1,avail/max(natural,1))
                        story.append(Image(BytesIO(data),width=natural*factor,height=height*72/160*factor,hAlign='LEFT'))
                        story.append(Spacer(1,5))
                    else:story.append(Paragraph(escape(_plain(step.value)),style['math']))
            else:
                story.append(Paragraph(escape(step.value),style['body']))
        if section.chart:
            png=pole_plot(section.chart)
            story.extend([Spacer(1,5),Image(BytesIO(png),width=11*cm,height=8.3*cm,hAlign='CENTER'),Spacer(1,5)])
    def footer(canvas,d):
        canvas.saveState();canvas.setFont('Helvetica',8);canvas.setFillColor(colors.HexColor('#5d7898'))
        canvas.drawString(1.65*cm,.9*cm,f'{doc.list_label} · Projeto de Sistemas de Controle')
        canvas.drawRightString(A4[0]-1.65*cm,.9*cm,str(d.page));canvas.restoreState()
    page.build(story,onFirstPage=footer,onLaterPages=footer)
    return buf.getvalue()


def build_list_zip(label,solve_fn,count):
    output=BytesIO()
    with ZipFile(output,'w',ZIP_DEFLATED) as arc:
        for idx in range(1,count+1):
            doc=solve_fn(label,idx)
            filename=f'{label}_Questao_{idx}'
            arc.writestr(f'{filename}.pdf',build_pdf(doc))
            arc.writestr(f'{filename}.html',build_html(doc))
    return output.getvalue()
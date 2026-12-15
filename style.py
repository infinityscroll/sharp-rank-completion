"""Small typesetter for this note. Requires ReportLab and DejaVu fonts."""
import os
import re
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor as ink
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph

paths=[Path(os.environ.get('DEJAVU','/usr/share/fonts/truetype/dejavu')),
       Path('/opt/homebrew/anaconda3/lib/python3.12/site-packages/matplotlib/mpl-data/fonts/ttf')]
try:
    import matplotlib
    paths.append(Path(matplotlib.get_data_path())/'fonts/ttf')
except ImportError:
    pass
root=next((x for x in paths if (x/'DejaVuSerif-Italic.ttf').exists()),None)
if not root:
    raise SystemExit('Set DEJAVU to the directory containing DejaVuSerif-Italic.ttf and the other DejaVu faces.')
for name,file in [('body','Serif'),('bold','Serif-Bold'),('ital','Serif-Italic'),('bi','Serif-BoldItalic'),('ui','Sans'),('uiB','Sans-Bold'),('mono','SansMono')]:
    pdfmetrics.registerFont(TTFont(name,str(root/f'DejaVu{file}.ttf')))
for family,names in [('body',['body','bold','ital','bi']),('ui',['ui','uiB','ui','uiB'])]:
    pdfmetrics.registerFontFamily(family,*names)
W,H=A4
M=53
L=W-2*M
navy='#162a38'
black='#172932'
grey='#425764'
accent='#096761'
muted='#ebf4f1'
rule='#c4d4d6'

def rich(text):
    text=text.replace('∖','<font name="ui">∖</font>')
    text=re.sub(r'`([^`]+)`',r'<font name="mono" size="9">\1</font>',text)
    text=re.sub(r'\*([^*]+)\*',r'<i>\1</i>',text)
    return text

class Note:
    def __init__(self,filename,title,short,pages):
        target=Path('output/pdf',filename)
        target.parent.mkdir(exist_ok=True,parents=True)
        self.c=canvas.Canvas(str(target),pagesize=A4,pageCompression=1)
        self.c.setAuthor('Jitendra Prajapati (project direction) and OpenAI Codex (AI-generated research)')
        self.c.setTitle(title)
        self.c.setCreator("OpenAI Codex and ReportLab")
        self.c.setSubject('Private research draft for independent review')
        self.page=0
        self.short=short
        self.pages=pages
    def text(self,x,y,s,font='ui',sz=9,col=black,right=False):
        c=self.c
        assert pdfmetrics.stringWidth(s,font,sz)<=L+2,(s,sz)
        c.setFillColor(ink(col))
        c.setFont(font,sz)
        (c.drawRightString if right else c.drawString)(x,y,s)
    def line(self,y,color=rule,width=.55):
        self.c.setStrokeColor(ink(color));self.c.setLineWidth(width)
        self.c.line(M,y,W-M,y)
    def shade(self,y,h,col=muted):
        self.c.setFillColor(ink(col));self.c.rect(M,y-h,L,h,stroke=0,fill=1)
    def finish(self):
        print('page',self.page,'remaining',round(self.y-52,1))
        self.line(46)
        self.text(M,30,'Research draft   /   15 December 2026',sz=8,col=grey)
        self.text(W-M,30,f'{self.page}    /    {self.pages}','uiB',8,accent,True)
        self.c.showPage()
    def new(self,title=None):
        if self.page:self.finish()
        self.page+=1
        self.text(M,H-34,self.short,'uiB',8.1,accent)
        self.text(W-M,H-34,'BINARY RANK-METRIC CODES','ui',7.9,grey,True)
        self.line(H-45,accent,1.1)
        self.y=H-63
        self.c.bookmarkPage(str(self.page))
        if title:
            self.c.addOutlineEntry(title,str(self.page))
            self.p(title,face='bold',sz=17.8,lead=22,after=13,col=navy)
    def p(self,txt,sz=10.85,lead=15.35,after=8.8,face='body',col=black,indent=0,align=0):
        st=ParagraphStyle('text',fontName=face,fontSize=sz,leading=lead,textColor=ink(col),alignment=align)
        o=Paragraph(rich(txt),st)
        w,h=o.wrap(L-2*indent,1000)
        self.y-=h;o.drawOn(self.c,M+indent,self.y)
        self.y-=after
    def h(self,txt):
        self.y-=3
        self.p(txt,sz=11.6,lead=15.1,after=5,face='uiB',col=accent)
    def eq(self,txt):
        self.p(txt,sz=11.2,lead=15.5,after=8,col=navy,align=1)
    def box(self,txt,sz=10.85,lead=15.75):
        st=ParagraphStyle('box',fontName='body',fontSize=sz,leading=lead,textColor=ink(navy))
        msg=Paragraph(rich(txt),st)
        w,h=msg.wrap(L-26,1000)
        self.shade(self.y,h+20)
        self.c.setFillColor(ink(accent));self.c.rect(M,self.y-h-20,2.5,h+20,stroke=0,fill=1)
        msg.drawOn(self.c,M+13,self.y-h-9)
        self.y-=h+31
    def table(self,fields,rows,widths,sz=9.1,h=21,left=(0,)):
        assert abs(sum(widths)-1)<0.0001
        for i,row in enumerate([fields]+rows):
            if i==0:self.shade(self.y,h,navy)
            elif i%2==1:self.shade(self.y,h,'#f1f5f5')
            x=M
            for j,(part,u) in enumerate(zip(row,widths)):
                w=L*u
                fnt='uiB' if i==0 else 'ui'
                pt=sz-.6 if i==0 else sz
                assert pdfmetrics.stringWidth(str(part),fnt,pt)<w-10,part
                self.text(x+6 if j in left else x+w-6,self.y-h*.5-pt*.34,str(part),fnt,pt,'#ffffff'if i==0 else navy,j not in left)
                x+=w
            self.y-=h
        self.line(self.y);self.y-=10
    def ref(self,i,url,txt):
        self.p(f'<b>[{i}]</b>  <a href="{url}" color="{accent}">{txt}</a>',sz=9.05,lead=12.2,face='ui',after=5)
    def done(self):
        assert self.page==self.pages
        self.finish()
        self.c.save()

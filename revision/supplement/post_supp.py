import sys
from docx import Document
from docx.shared import Mm, Pt
from docx.enum.section import WD_ORIENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
f=sys.argv[1]; d=Document(f)
for s in d.sections:
    s.orientation=WD_ORIENT.LANDSCAPE; s.page_width=Mm(297); s.page_height=Mm(210)
    s.top_margin=s.bottom_margin=Mm(20); s.left_margin=s.right_margin=Mm(20)
    p=s.footer.paragraphs[0]; p.alignment=1; r=p.add_run()
    for t,txt in [("begin",None),(None," PAGE "),("end",None)]:
        if t: e=OxmlElement("w:fldChar"); e.set(qn("w:fldCharType"),t)
        else: e=OxmlElement("w:instrText"); e.set(qn("xml:space"),"preserve"); e.text=txt
        r._r.append(e)
for p in d.paragraphs:
    p.paragraph_format.line_spacing=1.15
for t in d.tables:
    t.autofit=True
    for i,row in enumerate(t.rows):
        for c in row.cells:
            for p in c.paragraphs:
                p.paragraph_format.line_spacing=1.0; p.paragraph_format.space_after=Pt(0); p.paragraph_format.space_before=Pt(0)
                for r in p.runs:
                    r.font.size=Pt(8)
                    if i==0: r.bold=True
d.save(f)
from docx.shared import Mm as _Mm
d=Document(f)
TW=257
for t in d.tables:
    ncol=len(t.columns)
    L=[max(7,min(40,max(len(c.text) for c in col.cells))) for col in t.columns]
    L=[l**0.8 for l in L]; S=sum(L); W=[TW*l/S for l in L]
    tblPr=t._tbl.tblPr
    for el in tblPr.findall(qn('w:tblW')): tblPr.remove(el)
    tw=OxmlElement('w:tblW'); tw.set(qn('w:w'),str(int(TW*56.7))); tw.set(qn('w:type'),'dxa'); tblPr.append(tw)
    for el in tblPr.findall(qn('w:tblLayout')): tblPr.remove(el)
    lay=OxmlElement('w:tblLayout'); lay.set(qn('w:type'),'fixed'); tblPr.append(lay)
    for gc,w in zip(t._tbl.tblGrid.findall(qn('w:gridCol')),W): gc.set(qn('w:w'),str(int(w*56.7)))
    for row in t.rows:
        for c,w in zip(row.cells,W): c.width=_Mm(w)
d.save(f)

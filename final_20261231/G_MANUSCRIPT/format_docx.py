from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
d=Document('paper.docx')
sec=d.sections[0]
sec.page_width=Inches(8.27);sec.page_height=Inches(11.69)
sec.left_margin=sec.right_margin=Inches(.70)
sec.top_margin=Inches(.67);sec.bottom_margin=Inches(.65)
sec.footer_distance=Inches(.27);sec.header_distance=Inches(.25)
for name in ['Normal','Body Text','First Paragraph','Compact','Bibliography']:
 if not any(st.name==name for st in d.styles):continue
 st=next(st for st in d.styles if st.name==name);st.font.name='Liberation Serif';st.font.size=Pt(10.3);st.font.color.rgb=RGBColor.from_string('182F3F')
 pf=st.paragraph_format;pf.space_after=Pt(3.5);pf.space_before=Pt(0);pf.line_spacing=1.08;pf.widow_control=True
for name,size in [('Title',19),('Heading 1',14),('Heading 2',12.5),('Heading 3',11)]:
 st=next(st for st in d.styles if st.name==name);st.font.name='DejaVu Sans';st.font.size=Pt(size);st.font.bold=True;st.font.color.rgb=RGBColor.from_string('163143')
 pf=st.paragraph_format;pf.space_after=Pt(5);pf.space_before=Pt(8 if name!='Title' else 0);pf.keep_with_next=True;pf.widow_control=True
for name in ['Caption','Image Caption']:
 if any(st.name==name for st in d.styles):
  st=next(st for st in d.styles if st.name==name);st.font.name='DejaVu Sans';st.font.size=Pt(8.7);st.font.color.rgb=RGBColor.from_string('405766')
  st.paragraph_format.space_after=Pt(6);st.paragraph_format.keep_together=True
for i,p in enumerate(d.paragraphs[:-1]):
 if p.text.strip()=='and dynamics' or (p.text.strip().endswith(':') and len(p.text)<140):p.paragraph_format.keep_with_next=True
for sh in d.inline_shapes:
 ratio=sh.height/sh.width;sh.width=Inches(6.82);sh.height=int(sh.width*ratio)
# Footer page field
p=sec.footer.paragraphs[0];p.alignment=WD_ALIGN_PARAGRAPH.RIGHT
r=p.add_run('TIRG  |  Research draft  |  31 December 2026  ·  ');r.font.name='DejaVu Sans';r.font.size=Pt(8);r.font.color.rgb=RGBColor.from_string('566978')
fld=OxmlElement('w:fldSimple');fld.set(qn('w:instr'),'PAGE');p._p.append(fld)
d.save('TIRG_RESEARCH_DRAFT_20261231.docx')

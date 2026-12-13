"""Verify scoped revision content and preservation of the first-round package."""
from pathlib import Path
from collections import Counter
import csv,hashlib,json,zipfile
from lxml import etree as ET

OUT=Path(__file__).resolve().parent
R2=OUT.parent;R1=R2.parent/'round1'
NS={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main',
    'm':'http://schemas.openxmlformats.org/officeDocument/2006/math',
    'a':'http://schemas.openxmlformats.org/drawingml/2006/main'}
def root(path):
    with zipfile.ZipFile(path) as z:return ET.fromstring(z.read('word/document.xml'))
checks={}
for name in ['Manuscript-Clean','Supporting-Information-Clean']:
    old,new=[root(r/(name+'.docx')) for r in [R1,R2]]
    before=old.xpath('.//w:instrText/text()',namespaces=NS)
    after=new.xpath('.//w:instrText/text()',namespaces=NS)
    assert before==after,(name,'citation fields changed')
    with zipfile.ZipFile(R1/(name+'.docx')) as a,zipfile.ZipFile(R2/(name+'.docx')) as b:
        assert all(a.read(n)==b.read(n) for n in a.namelist() if n.startswith('word/media/'))
    assert not new.xpath('.//w:ins|.//w:del',namespaces=NS)
    assert '[CITE:' not in ''.join(new.xpath('.//w:t/text()',namespaces=NS))
    checks[name]=dict(citation_instruction_nodes_preserved=len(before),
        original_images=len(old.xpath('.//a:blip',namespaces=NS)),
        current_images=len(new.xpath('.//a:blip',namespaces=NS)))
old=root(R1/'Manuscript-Clean.docx');new=root(R2/'Manuscript-Clean.docx')
om=[''.join(x.xpath('.//m:t/text()',namespaces=NS)) for x in old.xpath('.//m:oMath',namespaces=NS)]
nm=[''.join(x.xpath('.//m:t/text()',namespaces=NS)) for x in new.xpath('.//m:oMath',namespaces=NS)]
assert len(om)==16 and len(nm)==15
assert Counter(om)-Counter(nm)==Counter([om[2],om[7]])
nums=[]
for table in new.findall('./w:body/w:tbl',NS):
    cells=table.findall('./w:tr/w:tc',NS)
    if len(cells)==2 and cells[0].find('.//m:oMath',NS) is not None:
        nums.append(''.join(cells[1].xpath('.//w:t/text()',namespaces=NS)))
assert nums==[f'({i})' for i in range(1,16)]
op=old.findall('./w:body/w:p',NS);np=new.findall('./w:body/w:p',NS)
assert [ET.tostring(x) for x in op[7:11]]==[ET.tostring(x) for x in np[7:11]],'abstract changed'
text=''.join(new.xpath('.//w:t/text()',namespaces=NS))
assert 'Scheme 1.' in text and 'Supplementary Figure 8' in text
assert 'CA 94305, USA' in text
expected=json.loads((R2/'round1-preservation.json').read_text())
assert all(hashlib.sha256((R1/n).read_bytes()).hexdigest()==v for n,v in expected.items())
assert (R1/'Manuscript-Marked.docx').read_bytes()==(R2/'Manuscript-Marked.docx').read_bytes()
rows=list(csv.DictReader((OUT/'G190E-six-replicate-event-metrics.csv').open()))
groups=Counter((x['state'],x['replicate']) for x in rows)
assert groups=={('apo','1'):200,('apo','2'):200,('apo','3'):200,('holo','1'):180,('holo','2'):180,('holo','3'):139}
assert max(float(x['time_ns']) for x in rows if (x['state'],x['replicate'])==('holo','3'))<78
assert all(0<=float(x['protein_structured_fraction'])<=1 for x in rows)
checks.update(round1_files_unchanged=len(expected),abstract_unchanged=True,equation_numbers=nums,
    scheme_1_present=True,marked_copy_unchanged=True,six_replicate_figure_rows=len(rows),
    holo_replicate_3_not_extrapolated=True)
(OUT/'structural-validation.json').write_text(json.dumps(checks,indent=2)+'\n')
print(json.dumps(checks,indent=2))

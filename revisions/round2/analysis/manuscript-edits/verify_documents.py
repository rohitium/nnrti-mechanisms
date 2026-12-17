"""Read-only content checks of the final author-edited round-two package.

Writes only structural-validation.json; never rebuilds submission documents.
"""
from pathlib import Path
from collections import Counter
from copy import deepcopy
import csv, hashlib, json
from docx import Document

OUT = Path(__file__).resolve().parent
R2 = OUT.parent.parent
R1 = R2.parent / 'round1'
names = ['Manuscript-Clean', 'Supporting-Information-Clean',
         'Response-to-Reviewers', 'Manuscript-Marked']
docs = {name: Document(R2 / (name + '.docx')) for name in names}
expected = json.loads((R2 / 'round1-preservation.json').read_text())
assert all(hashlib.sha256((R1 / n).read_bytes()).hexdigest() == v
           for n, v in expected.items())
for name in names[:3]:
    assert not docs[name]._element.xpath('.//w:ins|.//w:del|.//w:commentRangeStart'), name
source_paragraphs = [p.text for name in names[:2] for p in docs[name].paragraphs]
quotes = [p for p in docs['Response-to-Reviewers'].paragraphs
          if p.text.startswith('“') and p.text.endswith('”')]
assert len(quotes) == 11
for p in quotes:
    assert any(p.text[1:-1] in text for text in source_paragraphs), p.text
    assert all(run.italic for run in p.runs if run.text.strip()), p.text

def accepted_text(doc):
    el = deepcopy(doc._element)
    for x in el.xpath('.//w:del|.//w:moveFrom'):
        x.getparent().remove(x)
    return ''.join(el.xpath('.//w:body//w:t/text()|.//w:body//m:t/text()'))
assert accepted_text(docs['Manuscript-Marked']) == accepted_text(docs['Manuscript-Clean'])
assert docs['Manuscript-Marked']._element.xpath('.//w:ins|.//w:del')
labels = [t.cell(0, 1).text for t in docs['Manuscript-Clean'].tables
          if len(t.columns) == 2 and t.cell(0, 0)._tc.xpath('.//m:oMath')]
assert labels == [f'({i})' for i in range(1, 16)]
si = docs['Supporting-Information-Clean']
section = [i for i, p in enumerate(si.paragraphs) if p.text.startswith('10. Unfolding')][-1]
assert si.paragraphs[section + 1]._p.xpath('.//w:drawing')
assert si.paragraphs[section + 2].text.startswith('Supplementary Figure 8.')
assert si.paragraphs[-3].text == 'References'
assert si.paragraphs[-1].text.startswith('(2) Dunn')
codes = [x.text or '' for x in si._element.xpath('.//w:instrText')]
assert sum('ZOTERO_ITEM' in x for x in codes) == 2
assert sum('ZOTERO_BIBL' in x for x in codes) == 1
rows = list(csv.DictReader((OUT / 'G190E-six-replicate-event-metrics.csv').open()))
assert Counter((x['state'], x['replicate']) for x in rows) == {
    ('apo', '1'): 200, ('apo', '2'): 200, ('apo', '3'): 200,
    ('holo', '1'): 180, ('holo', '2'): 180, ('holo', '3'): 139}
checks = dict(round1_files_unchanged=len(expected), verbatim_italicized_quotes=len(quotes),
              marked_accepted_text_matches_clean=True, equation_numbers=labels,
              si_figure_before_text=True, si_references_last=True,
              si_zotero_citations=2, si_zotero_bibliography=True,
              six_replicate_figure_rows=len(rows))
(OUT / 'structural-validation.json').write_text(json.dumps(checks, indent=2) + '\n')
print(json.dumps(checks, indent=2))

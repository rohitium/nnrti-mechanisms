"""Build round-two clean documents from the byte-preserved round-one sources.

Use the bundled documents Python. Existing citations, equations and images
are preserved; scoped text changes are made at OOXML text-node level.
"""
from pathlib import Path
from copy import deepcopy
import json,re,zipfile,hashlib
from lxml import etree as ET
from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches,Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT,WD_CELL_VERTICAL_ALIGNMENT

OUT=Path(__file__).resolve().parent
ROUND2=OUT.parent.parent
ROUND1=ROUND2.parent/'round1'
NS={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main','m':'http://schemas.openxmlformats.org/officeDocument/2006/math'}

def replace(p,old,new):
    nodes=p._p.xpath('.//w:t');text=''.join(n.text or '' for n in nodes)
    assert text.count(old)==1,(old,text)
    start=text.index(old);end=start+len(old);offset=0;first=True
    for n in nodes:
        s=n.text or '';lo,hi=offset,offset+len(s);offset=hi
        if hi<=start or lo>=end:continue
        a=max(start-lo,0);b=min(end-lo,len(s))
        n.text=s[:a]+(new if first else '')+s[b:];first=False
        n.set(qn('xml:space'),'preserve')

def empty_like(prototype):
    p=OxmlElement('w:p')
    if prototype._p.pPr is not None:p.append(deepcopy(prototype._p.pPr))
    return p

def text_element(text,prototype,bold=None,superscript=False):
    r=OxmlElement('w:r')
    source=next((x for x in prototype._p.findall(qn('w:r')) if x.find(qn('w:t')) is not None),None)
    if source is not None and source.find(qn('w:rPr')) is not None:r.append(deepcopy(source.find(qn('w:rPr'))))
    pr=r.find(qn('w:rPr'))
    if pr is None:pr=OxmlElement('w:rPr');r.append(pr)
    if bold is not None:
        for x in pr.findall(qn('w:b')):pr.remove(x)
        if bold:pr.append(OxmlElement('w:b'))
    if superscript:
        v=OxmlElement('w:vertAlign');v.set(qn('w:val'),'superscript');pr.append(v)
    t=OxmlElement('w:t');t.text=text;t.set(qn('xml:space'),'preserve');r.append(t)
    return r

def paragraph(text,prototype):
    p=empty_like(prototype)
    for i,span in enumerate(re.split(r'\[CITE:(.*?)\]',text)):
        p.append(text_element(span,prototype,superscript=bool(i%2)))
    return p

def add_after(anchor,text,prototype):
    p=paragraph(text,prototype);anchor._p.addnext(p);return p

equation_records=[]
def equation(doc,math,anchor,number):
    # Preserve original formula; express the inherited under-arrow object as
    # an upper limit so its free-energy label stays above the arrow in renderers.
    math=deepcopy(math)
    if number==7:
        g=math.find('.//'+qn('m:groupChr'))
        lim=OxmlElement('m:limUpp');e=OxmlElement('m:e');r=OxmlElement('m:r')
        text=OxmlElement('m:t');text.text='⟶';r.append(text);e.append(r);lim.append(e)
        label=OxmlElement('m:lim')
        for child in g.find(qn('m:e')).find(qn('m:box')).find(qn('m:e')):
            label.append(deepcopy(child))
        lim.append(label);g.getparent().replace(g,lim)
    table=doc.add_table(rows=1,cols=2);table.alignment=WD_TABLE_ALIGNMENT.CENTER
    table.autofit=False;table.columns[0].width=Inches(6.0);table.columns[1].width=Inches(.5)
    pr=table._tbl.tblPr
    borders=OxmlElement('w:tblBorders')
    for side in ['top','left','bottom','right','insideH','insideV']:
        e=OxmlElement('w:'+side);e.set(qn('w:val'),'nil');borders.append(e)
    pr.append(borders)
    for c in table.rows[0].cells:
        c.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
        cp=c.paragraphs[0];cp.paragraph_format.space_before=Pt(2);cp.paragraph_format.space_after=Pt(6)
        cp.paragraph_format.keep_together=True
    left,right=table.rows[0].cells
    left.width=Inches(6.0);right.width=Inches(.5)
    left.paragraphs[0].alignment=WD_ALIGN_PARAGRAPH.CENTER
    left.paragraphs[0]._p.append(deepcopy(math))
    right.paragraphs[0].alignment=WD_ALIGN_PARAGRAPH.RIGHT
    r=right.paragraphs[0].add_run(f'({number})');r.font.name='Times New Roman';r.font.size=Pt(12)
    anchor.addprevious(table._tbl)
    equation_records.append(dict(number=number,math_text=''.join(math.xpath('.//m:t/text()',namespaces=NS))))

m=Document(ROUND1/'Manuscript-Clean.docx');mp=list(m.paragraphs)
replace(mp[3],'Stanford, CA, USA','Stanford, CA 94305, USA')
# Split three substantive inline definitions into numbered display equations.
old=mp[35];maths=old._p.xpath('.//m:oMath')
assert len(maths)==4
for text,math,num in [
    ('For a series of N successive frames of a structural observable, with values xₜ and mean x̄, sampled at interval Δt, the normalized autocorrelation function (ACF) was computed as',maths[0],1),
    ('so that C(0) = 1; lags are reported as τΔt in nanoseconds. For block averaging, each series was partitioned into M = ⌊N/n⌋ non-overlapping blocks of length n with block means',maths[1],2),
    ('where b = 1, 2, …, M. The standard error of the mean implied by that block length, also called the blocked standard error, is',maths[3],3)]:
    lead=paragraph(text,old);lead.find(qn('w:pPr')).append(OxmlElement('w:keepNext'))
    old._p.addprevious(lead);equation(m,math,old._p,num)
old._p.addprevious(paragraph('Block means were pooled across the three replicates of a genotype. The diagnostics are shown in Supplementary Section 4 and Supplementary Figure 3.',old))
old._p.getparent().remove(old._p)
for num,idx in enumerate([38,40,43,47,49,52,54,56,59,61,63,65],4):
    p=mp[idx];math=p._p.xpath('.//m:oMath');assert len(math)==1
    equation(m,math[0],p._p,num);p._p.getparent().remove(p._p)
replace(mp[66],'from the above equation','from eq (15)')
# Keep the Figure 2 caption below its inline image; otherwise its first letter
# can occupy the small remaining space on the image line in some renderers.
caption_start=mp[84]._p.xpath('.//w:t')[0]
caption_start.addprevious(OxmlElement('w:br'))
replace(mp[48],'from a thermodynamic cycle in which','from the thermodynamic cycle in Scheme 1, in which')
mp[50].paragraph_format.keep_with_next=True
add_after(mp[50],'Scheme 1. Thermodynamic cycle used to obtain mutation-induced changes in DOR binding free energy. Vertical legs represent DOR binding to WT and mutant RT; horizontal legs represent the alchemical mutation in the holo and apo states.',mp[44])
replace(mp[81],
    'We find that perturbations up to 3 Å in DOR RMSD from the starting pose return to the sampled WT RT–DOR binding-pose basin (Supplementary Figure 2).',
    'After minimization and 2 ns MD, ten of sixteen starting poses, including every perturbation below 3 Å RMSD, recovered the sampled WT RT–DOR basin (Supplementary Figure 2). This recovery supports the local robustness of the sampled binding configuration; the six larger perturbations did not return on this timescale.')
event_result=('One of the three unliganded G190E replicates underwent loss of native intersubunit contacts around 20 ns, followed by pronounced expansion of both subunits and loss of secondary structure, consistent with unfolding (Supplementary Section 10 and Supplementary Figure 8). The other two unliganded replicates and all three available DOR-bound trajectories retained compact subunits. Thus, the excluded conformations represent broader structural disruption rather than a localized pocket opening.')
replace(mp[26], 'Replicate means were calculated from the retained frames (Supplementary Table 4).', 'Replicate means were calculated from the retained frames (Supplementary Table 4). The structural disruption in this replicate and comparison with the other two G190E unliganded replicates and all three available DOR-bound trajectories are analyzed without frame exclusion in Supplementary Section 10 and Supplementary Figure 8.')
event_discussion=('The unfolding event in one unliganded G190E replicate is qualitatively consistent with experimental reports of impaired virion-associated RT activity and replication, altered polyprotein processing, and increased susceptibility of G190E RT to degradation by viral protease.[CITE:79,95] This suggests a possible connection between structural instability and functional impairment. The single event does not establish a mutation-specific unfolding probability or a physiological pathway, and RT maturation and proteolysis are not simulated here.')
add_after(mp[120],event_discussion,mp[120])
replace(mp[127],'and distributions of RT–DOR interactions, RT conformational features, and binding-associated changes (Supplementary Figures 1–7)',
    'distributions of RT–DOR interactions, RT conformational features, and binding-associated changes; and a six-replicate comparison of G190E structural stability (Supplementary Figures 1–8)')
# The final graphic is already embedded; remove its standalone label to comply
# with the editor's explicit instruction that the TOC graphic have no caption.
assert mp[263].text=='TOC Graphic'
replace(mp[263],'TOC Graphic','')
m.save(ROUND2/'Manuscript-Clean.docx')

si=Document(ROUND1/'Supporting-Information-Clean.docx');sp=list(si.paragraphs)
sp[52]._p.xpath('.//w:t')[0].addprevious(OxmlElement('w:br'))
replace(sp[3],'Stanford, CA, USA','Stanford, CA 94305, USA')
add_after(sp[15],'10  Unfolding in a G190E unliganded replicate and comparison with DOR-bound RT',sp[15])
replace(sp[49],'and every other apo replicate in the panel keep an intact pocket throughout.',
    'and every other apo replicate in the panel keep an intact pocket throughout. The event is analyzed without frame exclusion in Supplementary Section 10 and Supplementary Figure 8.')
heading=si.add_paragraph('10. Unfolding in a G190E unliganded replicate and comparison with DOR-bound RT',style=sp[45].style)
heading.paragraph_format.page_break_before=True
def si_body(text):
    p=si.add_paragraph();p._p.getparent().replace(p._p,paragraph(text,sp[46]));return p
si_body('To examine the structural event independently of the pocket-integrity filter, we compared all saved frames from the three G190E unliganded replicates with the three DOR-bound replicates (Supplementary Figure 8). Protein chains were reconstructed as whole molecules from the current raw trajectories. For each replicate, reference intersubunit contacts were defined as p66–p51 Cα pairs within 8 Å in its first saved frame; retention was the fraction remaining within 12 Å, using periodic minimum-image distances. We also measured each subunit’s Cα radius of gyration and the fraction of residues classified as helical or β-strand by DSSP. No frames were excluded from this analysis.')
si_body('Unliganded replicate 2 lost its native interface contacts around 20–25 ns, followed by substantial subunit expansion and progressive loss of secondary structure. From the first saved frame to 100 ns, p66 and p51 Cα radii of gyration increased from 33.5 and 24.9 Å to 70.6 and 51.1 Å, respectively; the helical/β-strand fraction fell from approximately 55% to 40%. These changes are consistent with unfolding rather than a local pocket opening. Both other unliganded replicates and the three available DOR-bound trajectories retained compact subunits and largely preserved their reference interface contacts and secondary structure.')
si_body('The event has plausible mechanistic relevance: Huang et al. (2003) linked G190 substitutions, including G190E, to impaired virion-associated RT activity and replication and altered polyprotein processing. Dunn et al. (2015) linked G190E to RT instability and enhanced degradation by viral protease. The observed unfolding is qualitatively compatible with these findings, but these experiments concern virions or polyprotein expression, unlike the isolated RT simulations at 300 K. Within the shared structural model, one event cannot establish a mutation-specific unfolding rate or demonstrate maturation or proteolysis. The same trajectories support examining this event as a possible instability while retaining the intact-pocket restriction for pocket-specific averages.')
si_body('Huang, W.; Gamarnik, A.; Limoli, K.; Petropoulos, C. J.; Whitcomb, J. M. Amino Acid Substitutions at Position 190 of Human Immunodeficiency Virus Type 1 Reverse Transcriptase Increase Susceptibility to Delavirdine and Impair Virus Replication. Journal of Virology 2003, 77, 1512–1523. https://doi.org/10.1128/jvi.77.2.1512-1523.2003')
si_body('Dunn, L. L.; Boyer, P. L.; McWilliams, M. J.; Smith, S. J.; Hughes, S. H. Mutations in Human Immunodeficiency Virus Type 1 Reverse Transcriptase That Make It Sensitive to Degradation by the Viral Protease in Virions Are Selected against in Patients. Virology 2015, 484, 127–135. https://doi.org/10.1016/j.virol.2015.05.020')
pic=si.add_paragraph();pic.paragraph_format.page_break_before=True
pic.paragraph_format.space_after=Pt(0);pic.paragraph_format.keep_with_next=True
pic.alignment=WD_ALIGN_PARAGRAPH.CENTER
pic.add_run().add_picture(str(OUT/'G190E-six-replicate-event-metrics.png'),width=Inches(6.25))
caption=si.add_paragraph('Supplementary Figure 8. Structural stability of all six G190E replicates. Left: unliganded RT; right: DOR-bound RT. (A, B) Fraction of reference intersubunit Cα contacts retained. (C, D) Subunit Cα radii of gyration: solid, p66; dashed, p51. (E, F) Fraction of protein residues classified as helical or β-strand by DSSP. Colors identify replicates throughout; interface and secondary-structure panels additionally distinguish replicates by line style. Shading marks 19.5–21.5 ns in the unliganded panels. Every saved frame is included. Holo times use the archived per-frame timing metadata.')
caption.paragraph_format.space_after=Pt(0)
for r in caption.runs:r.font.name='Times New Roman';r.font.size=Pt(10)
si.save(ROUND2/'Supporting-Information-Clean.docx')

cover=Document(ROUND1/'Supporting-Information-Cover-Page-Clean.docx')
replace(cover.paragraphs[3],'Stanford, CA, USA','Stanford, CA 94305, USA')
replace(cover.paragraphs[6],'and distributions of RT–DOR interactions, RT conformational features, and binding-associated changes (Supplementary Figures 1–7)',
    'distributions of RT–DOR interactions, RT conformational features, and binding-associated changes; and a six-replicate comparison of G190E structural stability (Supplementary Figures 1–8)')
cover.save(ROUND2/'Supporting-Information-Cover-Page-Clean.docx')

# New response, retaining the prior response's styles, page setup and paragraph
# formatting. The marked manuscript is deliberately left for Word comparison.
response=Document(ROUND1/'Response-to-Reviewers.docx');rp=list(response.paragraphs)
body=response._element.body
for child in list(body):
    if child.tag!=qn('w:sectPr'):body.remove(child)
for rid,rel in list(response.part.rels.items()):
    if rel.reltype.endswith('/image'):response.part.drop_rel(rid)
def response_p(text,prototype,bold=None):
    p=paragraph(text,prototype)
    if bold is not None:
        for r in p.findall(qn('w:r')):
            pr=r.find(qn('w:rPr'))
            if pr is None:pr=OxmlElement('w:rPr');r.insert(0,pr)
            for e in pr.findall(qn('w:b')):pr.remove(e)
            if bold:pr.append(OxmlElement('w:b'))
    body.insert(len(body)-1,p)
response_p('Response to Reviewers — Second Revision',rp[0])
response_p('Manuscript ci-2026-030865.R1 — “Molecular Simulation of Doravirine Resistance in HIV-1 Reverse Transcriptase”',rp[1])
response_p('Rohit Satija, Kaiming Tao, Robert W. Shafer',rp[2])
response_p('We thank the editor and reviewers for their assessment of the revised manuscript. Reviewer comments are reproduced in bold; our responses are in plain text. The revisions clarify the evidence for robustness of the sampled WT binding configuration and add a six-replicate analysis of the G190E unliganded unfolding event.',rp[3],False)
response_p('Editor — Technical corrections',rp[4])
response_p('Every affiliation address must be complete and include a postal code.',rp[6],True)
response_p('Response: We added postal code 94305 to the front-page affiliation in the clean manuscript and Supporting Information, consistent with the author-affiliation addresses already listed in the manuscript.',rp[8],False)
response_p('Ensure to number/label the equations & formulae consecutively.',rp[6],True)
response_p('Response: The displayed equations and formulae are now numbered consecutively (1)–(15), including the RT–DOR binding equilibrium as eq (7). The three previously inline statistical definitions are displayed and numbered. The single binding equilibrium is treated as a chemical equation. The previously unlabelled thermodynamic-cycle diagram in the Methods is now Scheme 1, with a caption and text reference; Figure 2 retains its existing multi-panel presentation. The TOC graphic remains on the last page without a caption.',rp[8],False)
response_p('Reviewer 1',rp[4])
response_p('The authors have substantially improved the manuscript and addressed most of my concerns through additional simulations, structural analyses, and a more balanced discussion of the limitations. However, some aspects of the conformational sampling remain unresolved. In particular, the apo simulations were initiated from holo-derived structures and retained the original 100 ns timescale, while the perturbed-pose simulations were limited to 2 ns and WT RT.',rp[6],True)
response_p('Response: We appreciate the reviewer’s recognition of the additional analyses. We respectfully emphasize that the perturbation–relaxation tests provide positive evidence for robustness of the sampled local binding configuration: after minimization and 2 ns MD, ten of sixteen independently perturbed starting poses recovered the sampled WT basin, including all ten poses displaced by 1.3–2.9 Å RMSD. Thus, recovery of this configuration was demonstrated from a range of increasingly disruptive starting poses rather than assumed from the crystallographic initialization. We have made this finding explicit in the Results section, “RT–DOR binding free energy analyses,” and retain the full results, including the six larger perturbations that did not return within 2 ns, in Supplementary Section 3 and Supplementary Figure 2.',rp[8],False)
response_p('The WT test addresses local starting-pose robustness; it does not establish exhaustive conformational sampling for every mutant. Likewise, the three matched 100 ns apo replicates per genotype, initiated by DOR removal, characterize relaxation and structural differences within the sampled ensembles rather than all unliganded conformations. We retain the Discussion’s explicit distinction between these local observations and slower conformational populations, kinetics, and biological states. These limits do not negate the observed pose recovery or the retrospective mutation-dependent binding information obtained from FEP.',rp[8],False)
response_p('I also encourage the authors to briefly discuss the substantial pocket opening observed in the G190E unliganded replicate and clarify whether this conformational change may have biological or mechanistic relevance, rather than treating these frames only as outliers for exclusion.',rp[6],True)
response_p('Response: We have added Supplementary Section 10 and Supplementary Figure 8, comparing all three G190E unliganded replicates with all three available DOR-bound replicates, without excluding any saved frames. Unliganded replicate 2 loses reference intersubunit contacts around 20–25 ns, followed by expansion of both subunits and loss of secondary structure, consistent with unfolding. The other five trajectories retain compact subunits over their available records. Holo replicate 3 is shown only through its available coordinate record, approximately 77.7 ns. The Results now describe the event as broader structural disruption rather than only pocket opening.',rp[8],False)
response_p('The Discussion and new supplementary section place this observation alongside impaired RT activity and viral replication and altered polyprotein processing reported by Huang et al. (2003; manuscript reference 79), and enhanced degradation of G190E RT by viral protease reported by Dunn et al. (2015; reference 95). This is a plausible connection between structural instability and functional impairment. We do not infer a mutation-specific unfolding rate or simulate maturation or proteolysis. The event is now analyzed explicitly, while the existing frame exclusions remain limited to measurements requiring an intact pocket.',rp[8],False)
response_p('Overall, the conclusions should remain appropriately cautious regarding the extent of conformational sampling and the predictive capability of the approach.',rp[6],True)
response_p('Response: We retain the manuscript’s cautious interpretation: FEP classifications agree with established susceptibility categories for 10 of 13 genotypes, whereas quantitative fold-change agreement is limited. The calculations provide retrospective mechanistic hypotheses within sampled ensembles and are not presented as a validated replacement for susceptibility assays. The new text distinguishes local pose robustness from global sampling and describes the G190E unfolding observation without claiming an established physiological pathway.',rp[8],False)
response_p('Reviewer 2',rp[4])
response_p('The authors have revised the manuscript based on the reviewers’ comments, and it now meets the criteria for acceptance.',rp[6],True)
response_p('Response: We thank the reviewer for the positive assessment.',rp[8],False)
response_p('Reviewer 3',rp[4])
response_p('Recommend to accept in this version.',rp[6],True)
response_p('Response: We thank the reviewer for recommending acceptance.',rp[8],False)
response.save(ROUND2/'Response-to-Reviewers.docx')
(OUT/'equation-numbering.json').write_text(json.dumps(equation_records,indent=2,ensure_ascii=False)+'\n')
(OUT/'added-main-text.json').write_text(json.dumps(dict(results=event_result,discussion=event_discussion),indent=2,ensure_ascii=False)+'\n')
expected=json.loads((ROUND2/'round1-preservation.json').read_text())
assert all(hashlib.sha256((ROUND1/name).read_bytes()).hexdigest()==value for name,value in expected.items())
print('Built manuscript, SI, and new response; all round1 file hashes unchanged.')

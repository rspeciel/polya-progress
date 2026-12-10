"""Assemble the audited mathematical components into one LaTeX manuscript."""
from pathlib import Path
import re
import subprocess

ROOT=Path(__file__).resolve().parent
PARTS=ROOT/'proof_parts'
PARTS.mkdir(exist_ok=True)

def tex_body(name):
    s=(ROOT/name).read_text()
    s=s.split('\\maketitle',1)[1].split('\\end{document}',1)[0]
    s=s.replace('\\section*{','\\subsection*{')
    s=re.sub(r'\\texttt\{([^{}]*\\_[^{}]*)\}',
             lambda m:r'\path{'+m.group(1).replace(r'\_', '_')+'}',s)
    return s.strip()+'\n'

for src,dst in [('weighted_bprime_tail_proof.tex','phase_derivative.tex'),
                ('weighted_mixed_macro_proof.tex','macro.tex'),
                ('weighted_reflection_proof.tex','reflection.tex')]:
    (PARTS/dst).write_text(tex_body(src))

def math_notation(code):
    # These source notes use inline code exclusively for mathematics,
    # filenames and DOIs. Preserve actual code blocks without changes.
    if re.search(r'\.(?:md|py|tex|csv|so|json)\b',code) or code.startswith('10.'):
        return '`'+code+'`'
    code=code.replace('kmu',r'k\mu').replace('integral ',r'\int ')
    code=re.sub(r'\bin Z\b',r'\\in \\mathbb{Z}',code)
    code=re.sub(r'_(first|last)\b',lambda m:'_{\\mathrm{'+m.group(1)+'}}',code)
    # Convert balanced sqrt(...) and exponent (...) groups.
    def groups(s):
        pos=0;out=''
        while pos<len(s):
            pref=None
            if s.startswith('sqrt(',pos):pref=r'\sqrt{';begin=pos+5
            elif s.startswith('^(',pos):pref='^{';begin=pos+2
            if pref is None:out+=s[pos];pos+=1;continue
            depth=1;end=begin
            while end<len(s) and depth:
                if s[end]=='(':depth+=1
                elif s[end]==')':depth-=1
                end+=1
            if depth:raise ValueError('Unbalanced inline math: '+s)
            out+=pref+groups(s[begin:end-1])+'}';pos=end
        return out
    code=groups(code)
    greek=['epsilon','infinity','infty','lambda','kappa','theta','alpha','sigma',
           'delta','Delta','beta','phi','Psi','psi','rho','eta','ell','mu','nu','xi','pi']
    for name in greek:
        target='infty' if name=='infinity' else name
        code=re.sub(r'(?<![A-Za-z\\])'+name+r'(?![A-Za-z])',lambda m:'\\'+target,code)
    for name in ['arcsin','arccos','cos','sin','cot','log','exp','inf','sup','sum','int']:
        code=re.sub(r'(?<![A-Za-z\\])'+name+r'(?![A-Za-z])',lambda m:'\\'+name,code)
    for name in ['floor','ceil','frac']:
        code=re.sub(r'\b'+name+r'\b',lambda m:r'\operatorname{'+name+'}',code)
    code=code.replace('>=',r'\ge ').replace('<=',r'\le ').replace('*',r'\,')
    return '$'+code+'$'

def md_latex(text,dst):
    pieces=re.split(r'(```.*?```)',text,flags=re.S)
    text=''.join(piece if piece.startswith('```') else
                 re.sub(r'`([^`]+)`',lambda m:math_notation(m.group(1)),piece)
                 for piece in pieces)
    text=text.replace('https://www.impan.pl/shop/en/publication/transaction/download/product/82887',
                      '<https://www.impan.pl/shop/en/publication/transaction/download/product/82887>')
    result=subprocess.run(['pandoc','--from=markdown+tex_math_single_backslash',
                           '--to=latex','--listings'],input=text,text=True,
                          capture_output=True,check=True)
    latex=result.stdout
    if dst in ('nonzero.tex','disk.tex'):
        latex=latex.replace(r'\epsilon',r'\varepsilon')
    if dst=='nonzero.tex':
        latex=latex.replace(r'I\_n',r'\(I_n\)')
        latex=re.sub(r'(\d+)/10\\\^\{\}6',lambda m:r'\('+m.group(1)+r'/10^6\)',latex)
    prefix=Path(dst).stem+'-'
    latex=re.sub(r'\\(hypertarget|label|hyperlink)\{([^{}]+)\}',
                 lambda m:'\\'+m.group(1)+'{'+prefix+m.group(2)+'}',latex)
    (PARTS/dst).write_text(latex)

s=(ROOT/'sharp_nonzero_correlation_proof.md').read_text()
s=s.split('\n',1)[1]
s=s.replace('This is an internal proof for audit. It does not modify the attached research plan.','')
s=s.replace('With the notation of the attachment,','With the notation of the manuscript,')
s=s.replace('already imported in the parent investigation','of Filonov, Levitin, Polterovich, and Sher')
md_latex(s,'nonzero.tex')

s=(ROOT/'sharp_centered_correlation_proof.md').read_text()
s=s[s.index('Define the exact classical action difference'):s.index('## 3. Widths')]
md_latex(s,'centered_base.tex')
s=(ROOT/'sharp_centered_low_frequency_proof.md').read_text().split('\n',1)[1]
s=re.sub(r'This supplements.*?used below\.','The exact-action Fresnel estimate and the sampling lemma proved above will be used throughout.',s,flags=re.S)
s=s.replace('],ds.',']\\,ds.')
s=s.replace('In particular, the previous bound `L_0>=6k/5-25` holds already from `k=50` on the full previously stated width range.',
            'The intermediate estimates are recorded because they provide the large-width part of the final argument.')
s=s.replace('## Further improvement available: integrated midpoint error',
            '## Integrated midpoint error')
s=s.replace('For use in lowering the frequency threshold further, (6) can be replaced by the sharper estimate',
            'For the proof of (0), replace (6) by the integrated estimate')
s=s.replace('The proof of this strongest version is given in the final section, using the integrated midpoint estimate. The independently valid intermediate bounds are',
            'The bound (0), used in the main argument, is proved in the final subsection using the integrated midpoint estimate. We also establish')
s=s.replace('The inequalities (1) and (2) above do not rely on this additional improvement.','')
s=s.replace('## Stronger final bound: `L_0 >= 7k/5` for `k>=100`','## Proof of (0)')
s=s.replace('The following code is appended to the previous exact certificate and has also been executed successfully:',
            'Continue the preceding exact certificate with:')
md_latex(s,'centered_improved.tex')

s=(ROOT/'sharp_disk_remainder_proof.md').read_text().split('\n',1)[1]
s=s.replace('previously checked FLPS Bessel-phase enclosure','FLPS Bessel-phase enclosure')
s=s.replace('normalized as in the route manuscript',r'normalized in \eqref{eq:fnd-phase-definitions}')
md_latex(s,'disk.tex')

# Give every displayed equation a unique appendix tag, preserving all
# code listings and function arguments such as f(1) and F^{(4)}.
tag_specs={
    'phase_derivative.tex':{str(i):'A.'+str(i) for i in range(1,12)},
    'phase_finite.tex':{'F1':'A.12','F2':'A.13'},
    'nonzero.tex':{str(i):'B.'+str(i) for i in range(1,18)},
    'centered_base.tex':{str(i):'C.'+str(i-1) for i in range(2,6)},
    'centered_improved.tex':{str(i):'C.'+str(i+5) for i in range(16)},
    'macro.tex':{str(i):'D.'+str(i) for i in range(1,14)},
    'disk.tex':{str(i):'E.'+str(i) for i in range(1,20)},
    'reflection.tex':{str(i):'F.'+str(i) for i in range(1,12)}|{'1a':'F.1a'},
}
for name,mapping in tag_specs.items():
    path=PARTS/name
    chunks=re.split(r'(\\begin\{(?:lstlisting|verbatim)\}.*?\\end\{(?:lstlisting|verbatim)\})',
                    path.read_text(),flags=re.S)
    for index,chunk in enumerate(chunks):
        if chunk.startswith(r'\begin{'):continue
        chunk=re.sub(r'(?<![A-Za-z0-9_\\{}])\((\d+[a-z]?|F[12])\)',
                     lambda m:'('+mapping.get(m.group(1),m.group(1))+')',chunk)
        chunk=re.sub(r'\\tag\{([^{}]+)\}',
                     lambda m:r'\tag{'+mapping.get(m.group(1),m.group(1))+'}',chunk)
        chunks[index]=chunk
    path.write_text(''.join(chunks))

print('Assembled proof components in',PARTS)

"""Assemble two independently compilable documents and exact local bibliographies.

Compile both, rerun this script, then compile both again to refresh the
plain (deliberately non-hyperlinked) cross-document theorem references.
"""
from pathlib import Path
import hashlib, json, re
R=Path(__file__).resolve().parent
MAIN=['main_intro.tex','main_literature.tex','main_e4.tex','main_e6.tex','main_functional_results.tex','main_closing.tex']
GROUPS=json.loads((R/'appendix_groups.json').read_text(encoding='utf-8'))
def read(p): return (R/p).read_text(encoding='utf-8')
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def demote(s):
    if not re.search(r'(?m)^\s*\\section\*?\{',s): return s
    levels={'section':'subsection','subsection':'subsubsection','subsubsection':'paragraph'}
    return re.sub(r'\\(section|subsection|subsubsection)(\*?)(?=\{)',lambda m:'\\'+levels[m[1]]+m[2],s)
def labels(s): return set(re.findall(r'\\label\{([^}]+)\}',s))
def refs(s): return set(re.findall(r'\\(?:ref|eqref|pageref)\{([^}]+)\}',s))
def cited(s):
    out=[]
    for m in re.finditer(r'\\cite(?:\[[^]]*\])*\{([^}]+)\}',s):
        for k in m[1].split(','):
            if k.strip() not in out: out.append(k.strip())
    return out
def aux_values(path):
    if not path.exists(): return {}
    return {m[1]:(m[2],m[3]) for m in re.finditer(r'\\newlabel\{([^}]+)\}\{\{([^}]*)\}\{([^}]*)\}',path.read_text(encoding='utf-8'))}
def transform(s,external,macro):
    def change(m):
        if m[2] not in external: return m[0]
        if m[1]=='pageref': raise ValueError('Cross-document page reference needs explicit prose: '+m[2])
        x='\\'+macro+'{'+m[2]+'}'
        return '('+x+')' if m[1]=='eqref' else x
    return re.sub(r'\\(ref|eqref|pageref)\{([^}]+)\}',change,s)
def stub(path,keys,source,prefix,seed):
    values=aux_values(source) or aux_values(R/'reference_seeds'/source.with_suffix('.tex').name)
    lines=['% External references are plain text: no false internal hyperlink targets.','\\makeatletter']
    unresolved=[]
    for k in sorted(keys):
        value=values.get(k)
        if value is None:
            value=seed.get(k,('??','0'))
            if value[0]=='??': unresolved.append(k)
            elif prefix=='S-' and not value[0].startswith('S-'): value=(prefix+value[0],value[1])
        number=value[0]
        if prefix=='M-' and not number.startswith(prefix): number=prefix+number
        lines.append('\\@namedef{r@'+k+'}{{'+number+'}{'+value[1]+'}{}{}{}}')
    lines.append('\\makeatother')
    path.write_text('\n'.join(lines)+'\n',encoding='utf-8')
    return unresolved

def empty_tex_comments(text):
    out=[]
    for line in text.splitlines(keepends=True):
        ending='\n' if line.endswith('\n') else ''
        body=line.rstrip('\r\n')
        for i,c in enumerate(body):
            if c!='%': continue
            backslashes=0; j=i-1
            while j>=0 and body[j]=='\\': backslashes+=1; j-=1
            if backslashes%2==0:
                body=body[:i+1]; break
        out.append(body+ending)
    return ''.join(out)

def main():
    a=R/'assembled_main'; b=R/'assembled_supplement'
    a.mkdir(exist_ok=True);b.mkdir(exist_ok=True)
    mains={name:read(name) for name in MAIN}
    apps={name:demote(read('appendix_sources/'+name)) for _,_,names in GROUPS for name in names}
    name='citing_work_intro.tex'
    apps[name]=apps[name].replace(r'\label{sec:response-citing-work}',r'\label{sec:response-citing-work}\label{sec:compact-later-literature}')
    guide=read('companion_reading_guide.tex')
    abstract=read('main_abstract.tex')
    mt=abstract+'\n'+'\n'.join(mains.values())
    st=guide+'\n'+'\n'.join(apps.values())
    ml=labels(mt)|{'sec:main-references'}
    sl=labels(st)|{lab for _,lab,_ in GROUPS}|{'sec:supplement-references'}
    mr=refs(mt); sr=refs(st)
    missing=sorted((mr|sr)-(ml|sl))
    crossm=mr-ml;crosss=sr-sl
    if missing: raise ValueError('Unresolved logical labels: '+str(missing))
    if ml&sl: raise ValueError('Shared labels: '+str(ml&sl))
    for name,s in mains.items(): (a/name).write_text(transform(s,crossm,'suppref'),encoding='utf-8')
    for name,s in apps.items(): (b/name).write_text(transform(s,crosss,'mainref'),encoding='utf-8')
    (b/'companion_reading_guide.tex').write_text(transform(guide,crosss,'mainref'),encoding='utf-8')
    raw=read('references_input.tex')
    matches=list(re.finditer(r'\\bibitem\{([^}]+)\}',raw))
    bib={m[1]:raw[m.start():matches[i+1].start() if i+1<len(matches) else len(raw)].strip() for i,m in enumerate(matches)}
    mc=cited(mt);sc=cited(st)
    for out,keys in [(a,mc),(b,sc)]:
        absent=set(keys)-set(bib)
        if absent: raise ValueError('Missing bibliography items: '+str(absent))
        (out/'references.tex').write_text('\n\n'.join(bib[k] for k in keys)+'\n',encoding='utf-8')
    seed={}
    um=stub(a/'external_labels.tex',crossm,R/'technical_appendices.aux','S-',seed)
    us=stub(b/'external_labels.tex',crosss,R/'hexagon_main.aux','M-',seed)
    pre=read('preamble.tex')
    title=r'''\title{Generation and indexing near functional digraphs\\[1ex]
\large Exact excess, implicit weighted alphabets, and complete backgrounds}
\author{Nuutti Kuosa}
\date{30 November 2026}
'''
    doc=pre+r'\hypersetup{pdfauthor={Nuutti Kuosa},pdftitle={Generation and indexing near functional digraphs},pdfsubject={Exact excess, implicit weighted alphabets, and complete backgrounds}}'+'\n'+r'\newcommand{\suppref}[1]{\ref*{#1}}'+'\n'+r'\input{assembled_main/external_labels.tex}'+'\n'+title+r'''
\begin{document}
\maketitle
\begin{abstract}
'''+abstract+r'''
\end{abstract}
\clearpage
\setcounter{tocdepth}{2}
\tableofcontents
\medskip
\noindent\textbf{Reading the two documents.}
This paper states the graph classes, computational contracts, main results,
proof ideas and literature comparisons. The separate \emph{Technical
appendices}, available as
\href{https://hexagonmath.org/2611.01504}{hexagon:2611.01504},
contain the complete proofs and cost ledgers. References
prefixed S-A through S-H identify that companion; ordinary numbered
references identify this paper. Each document has its own bibliography.
\clearpage
'''
    doc+='\n'.join(r'\input{assembled_main/'+n+'}' for n in MAIN)
    doc+=r'''
\clearpage
\phantomsection\addcontentsline{toc}{section}{References}
\label{sec:main-references}
\markboth{References}{}
\small
\begin{thebibliography}{999}
\setlength{\itemsep}{3pt plus 1pt minus 1pt}
\input{assembled_main/references.tex}
\end{thebibliography}
\end{document}
'''
    (R/'hexagon_main.tex').write_text(doc,encoding='utf-8')
    doc=pre+r'\hypersetup{pdfauthor={Nuutti Kuosa},pdftitle={Technical appendices: Companion to Generation and indexing near functional digraphs},pdfsubject={Complete proofs, cost analyses and additional examples}}'+'\n'+r'\newcommand{\mainref}[1]{\ref*{#1}}'+'\n'+r'\input{assembled_supplement/external_labels.tex}'+r'''
\renewcommand{\DocumentShortTitle}{Technical appendices}
\title{Technical appendices\\[1ex]
\large Companion to Generation and indexing near functional digraphs}
\author{Nuutti Kuosa}
\date{30 November 2026}
\makeatletter
\renewcommand*{\l@section}{\@dottedtocline{1}{0em}{3.4em}}
\renewcommand*{\l@subsection}{\@dottedtocline{2}{3.4em}{4.2em}}
\renewcommand*{\@pnumwidth}{2.2em}
\renewcommand*{\@tocrmarg}{3.2em}
\makeatother
\begin{document}
\maketitle
\input{assembled_supplement/companion_reading_guide.tex}
\normalsize
\clearpage
\setcounter{tocdepth}{2}
\tableofcontents
\clearpage
\appendix
\renewcommand{\thesection}{S-\Alph{section}}
'''
    for i,(title,lab,names) in enumerate(GROUPS):
        if i: doc+='\n\\clearpage\n'
        doc+='\n\\normalsize\n'
        doc+='\\section{'+title+'}\n\\label{'+lab+'}\n'
        doc+='\n'.join(r'\input{assembled_supplement/'+n+'}' for n in names)+'\n'
    doc+=r'''
\clearpage
\phantomsection\addcontentsline{toc}{section}{References}
\label{sec:supplement-references}
\markboth{References}{}
\small
\begin{thebibliography}{999}
\setlength{\itemsep}{3pt plus 1pt minus 1pt}
\input{assembled_supplement/references.tex}
\end{thebibliography}
\end{document}
'''
    (R/'technical_appendices.tex').write_text(doc,encoding='utf-8')
    for path in [R/'hexagon_main.tex',R/'technical_appendices.tex',*a.glob('*.tex'),*b.glob('*.tex')]:
        path.write_text(empty_tex_comments(path.read_text(encoding='utf-8')),encoding='utf-8')
    result={'main_files':MAIN,'appendix_sources':len(apps),'main_bibliography_count':len(mc),'supplement_bibliography_count':len(sc),'main_citations':mc,'supplement_citations':sc,'main_external_refs':sorted(crossm),'supplement_external_refs':sorted(crosss),'unresolved_external_numbers_main':um,'unresolved_external_numbers_supplement':us,'local_label_counts':[len(ml),len(sl)],'missing_labels':missing,'input_sha256':{str(p.relative_to(R)):sha(p) for p in list(R.glob('main_*.tex'))+list((R/'appendix_sources').glob('*.tex'))}}
    (R/'split_source_check.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k in ['appendix_sources','main_bibliography_count','supplement_bibliography_count','unresolved_external_numbers_main','unresolved_external_numbers_supplement','missing_labels']},indent=2))
if __name__=='__main__': main()

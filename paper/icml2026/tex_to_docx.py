"""Quick LaTeX->DOCX text dump. Strips macros, preserves sections + paragraphs."""
import re
from pathlib import Path
from docx import Document

src = Path(__file__).parent / "affinage.tex"
out = Path(__file__).parent / "affinage.docx"
text = src.read_text()

# strip preamble before \begin{document}
text = text.split(r"\begin{document}", 1)[1]
text = text.split(r"\end{document}", 1)[0]
# drop comments
text = re.sub(r"(?<!\\)%.*", "", text)
# kill the twocolumn title block
text = re.sub(r"\\twocolumn\[.*?\]", "", text, flags=re.DOTALL)
text = re.sub(r"\\printAffiliationsAndNotice\{\}", "", text)
text = re.sub(r"\\bibliographystyle\{[^}]*\}", "", text)
text = re.sub(r"\\bibliography\{[^}]*\}", "", text)
text = re.sub(r"\\appendix|\\onecolumn", "", text)

def strip_inline(s):
    # figures and tables: replace with placeholder
    s = re.sub(r"\\begin\{figure\*?\}.*?\\end\{figure\*?\}",
               "[FIGURE]", s, flags=re.DOTALL)
    s = re.sub(r"\\begin\{table\}.*?\\end\{table\}",
               "[TABLE]", s, flags=re.DOTALL)
    s = re.sub(r"\\begin\{abstract\}|\\end\{abstract\}", "", s)
    # citations
    s = re.sub(r"\\cite[a-z]*\*?(\[[^\]]*\])?\{([^}]*)\}",
               lambda m: f"[{m.group(2)}]", s)
    s = re.sub(r"\\cref\{([^}]*)\}", r"(\1)", s)
    # text-formatting
    s = re.sub(r"\\textbf\{([^}]*)\}", r"\1", s)
    s = re.sub(r"\\emph\{([^}]*)\}", r"\1", s)
    s = re.sub(r"\\textit\{([^}]*)\}", r"\1", s)
    s = re.sub(r"\\texttt\{([^}]*)\}", r"\1", s)
    s = re.sub(r"\\label\{[^}]*\}", "", s)
    # math/special
    s = s.replace(r"\$", "$").replace(r"\%", "%").replace(r"\&", "&")
    s = s.replace("---", "—").replace("--", "–")
    s = s.replace("``", "“").replace("''", "”")
    s = re.sub(r"\\[a-zA-Z]+\*?", "", s)  # nuke remaining macros
    s = s.replace("{", "").replace("}", "")
    return s

doc = Document()
doc.add_heading("Affinage: A Genome-Scale, Mechanism-Grounded Gene Annotator", 0)
doc.add_paragraph("Matteo Di Bernardo, Iain M. Cheeseman")
doc.add_paragraph("Whitehead Institute / MIT Department of Biology")

# split on \section / \section*
parts = re.split(r"\\section\*?\{([^}]*)\}", text)
# parts[0] is content before first section (abstract + preamble bits)
intro = strip_inline(parts[0]).strip()
if intro:
    doc.add_heading("Abstract", 1)
    for para in re.split(r"\n\s*\n", intro):
        para = " ".join(para.split())
        if para:
            doc.add_paragraph(para)

for i in range(1, len(parts), 2):
    title = strip_inline(parts[i]).strip()
    body = strip_inline(parts[i+1]).strip()
    doc.add_heading(title, 1)
    for para in re.split(r"\n\s*\n", body):
        para = " ".join(para.split())
        if para:
            doc.add_paragraph(para)

doc.save(out)
print(f"wrote {out}")

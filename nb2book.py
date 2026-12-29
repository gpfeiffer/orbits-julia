#!/usr/bin/env python3
"""
Build the book PDF from the notebooks in notebooks/.

Adapted from the CS2101 production line (~/cs2101/jupyter/nb2book.py).

For each chapter notebook:
  1. Execute all cells in memory (Julia kernel named in the notebook).
     The notebooks on disk are never modified: they are kept without outputs.
  2. Turn the title cell into a plain chapter heading: drop the repeated
     course title and byline, and the "N. " in front of the chapter title
     (LaTeX numbers the chapters itself).
  3. Move the exercise solutions -- code cells tagged hide-cell and the
     <details> proof blocks -- into an appendix, under their exercise
     numbers, leaving a page reference behind, and each solution a page
     reference back to its exercise.
  4. Index the running text and the exercises (not the preface or the
     solutions): the bold terms and the section headings listed in
     index-terms.txt, the exercise titles, and the functions defined in the
     code cells.  Entries from the exercises get their page numbers in
     italics.
  5. Export to LaTeX via nbconvert, with
       - templates/book: a Unicode monospace font, and coloured boxes for
         the notebooks' <div class="alert alert-KIND"> blocks,
       - templates/book/alerts.lua: the pandoc filter that produces them.

The preface (notebooks/preface.ipynb, markdown only) is exported as is, as
an unnumbered chapter in the front matter.

Then:
  6. Assemble _book_build/book.tex with \\documentclass{book}: the preface,
     one chapter per notebook, the Solutions appendix and the index; compile
     with xelatex, run makeindex, and compile twice more (for the index, the
     table of contents and page references), and copy the result to
     exports/book.pdf.

Usage:  python3 nb2book.py
"""

import base64, io, os, re, shutil, subprocess
from copy import deepcopy
from pathlib import Path

import nbformat
import numpy as np
from PIL import Image, PngImagePlugin
from scipy import ndimage
from nbconvert.exporters import LatexExporter
from nbconvert.filters import pandoc as _pandoc_mod
from nbconvert.preprocessors import ExecutePreprocessor

ROOT = Path(__file__).parent.resolve()
NB_DIR = ROOT / 'notebooks'
BUILD = ROOT / '_book_build'
OUTPUT = ROOT / 'exports' / 'book.pdf'
TEMPLATE_DIR = ROOT / 'templates'
TEMPLATE_NAME = 'book'
LUA_FILTER = TEMPLATE_DIR / TEMPLATE_NAME / 'alerts.lua'
INDEX_TERMS = ROOT / 'index-terms.txt'

TITLE = 'Reflection Groups in Action'
SUBTITLE = 'Algorithms for Orbits, Cosets and Vectors'
AUTHOR = r'Götz Pfeiffer \\ University of Galway'

PREFACE = 'preface'      # markdown only: not executed, unnumbered
CHAPTERS = ['orbits', 'coxeter', 'enumerate', 'linear', 'computing']

CELL_TIMEOUT = 1800   # seconds; the E7 conjugacy classes take a while


# ── pandoc: alert boxes, and lists right after a paragraph ────────────────────
# nbconvert renders every markdown cell through convert_pandoc.  Add the
# alert-box filter, and enable lists_without_preceding_blankline so that a
# list starting on the line right after a paragraph renders as a list, the
# way Jupyter renders it.
_orig_convert_pandoc = _pandoc_mod.convert_pandoc

def _convert_pandoc(source, from_format, to_format, extra_args=None):
    if 'markdown' in from_format:
        from_format += '+lists_without_preceding_blankline'
        extra_args = list(extra_args or []) + [f'--lua-filter={LUA_FILTER}']
    return _orig_convert_pandoc(source, from_format, to_format, extra_args=extra_args)

_pandoc_mod.convert_pandoc = _convert_pandoc


# ── notebook transformations ──────────────────────────────────────────────────
TITLE_LINE = re.compile(r'^#\s+\d+\.\s+(.*)$', re.MULTILINE)
EXERCISE = re.compile(r'^\*\*Exercise (\d+\.\d+)')
EXERCISE_TITLE = re.compile(r'^\*\*Exercise \d+\.\d+\*\*\s*\(([^)$\n]+)\)')
JULIA_LOGO = re.compile(r'<img src="images/julia\.png"[^>]*>')
DETAILS = re.compile(r'<details>\s*<summary>(.*?)</summary>\s*', re.DOTALL)
IMAGE_LINE = re.compile(r'(?m)^(!\[[^\]]*\]\([^)]*\))\n(?=!\[)')
LINKED_IMAGE = re.compile(r'(?m)^\[!\[([^\]]*)\]\(([^)]*)\)\]\(([^)]*)\)[ \t]*$')
BOLD = re.compile(r'\*\*([^*\n]{2,60})\*\*')
LABEL = re.compile(r'(Exercise|Theorem|Definition|Lemma|Proof|Remarks?|Input|Output|Note|Why|Part \d|\d+\.?(?:\s|$))')
HEADING = re.compile(r'(?m)^#{2,3}\s+(.*\S)\s*$')
FUNCTION = re.compile(r'(?m)^(?:function\s+([A-Za-z_][\w!]*)\s*\(|([A-Za-z_][\w!]*)\([^\n]*\)\s*=(?!=))')


def chapter_title(nb):
    """Reduce the title cell to "# Title"; return the title."""
    first = nb.cells[0]
    m = TITLE_LINE.search(first.source)
    assert first.cell_type == 'markdown' and m, 'no "# N. Title" in the first cell'
    first.source = '# ' + m.group(1).strip()
    return m.group(1).strip()


def is_solution(cell):
    if cell.cell_type == 'code':
        return 'hide-cell' in cell.metadata.get('tags', [])
    return '<details>' in cell.source


def unhide(cell):
    """A solution as it appears in the appendix: nothing collapsed."""
    cell = deepcopy(cell)
    if cell.cell_type == 'code':
        cell.metadata.pop('jupyter', None)
        cell.metadata.pop('tags', None)
    else:
        summary = DETAILS.search(cell.source)
        label = re.sub(r'</?b>', '**', summary.group(1)) if summary else ''
        cell.source = DETAILS.sub(label + '\n', cell.source).replace('</details>', '')
    return cell


def split_solutions(nb):
    """Move solution cells out of nb; return [(exercise, [cells])]."""
    kept, solutions, exercise, noted = [], [], None, set()
    for cell in nb.cells:
        if cell.cell_type == 'markdown':
            m = EXERCISE.match(cell.source)
            if m:
                exercise = m.group(1)
                # an anchor at the exercise, for the link back from its solution
                # (nbconvert puts no blank line before a raw cell, hence the \par)
                kept.append(nbformat.v4.new_raw_cell(
                    f'\\par\\leavevmode\\phantomsection\\label{{ex:{exercise}}}%',
                    metadata={'raw_mimetype': 'text/latex'}))
        if not is_solution(cell):
            kept.append(cell)
            continue
        assert exercise, 'solution cell before the first exercise'
        if exercise not in noted:
            noted.add(exercise)
            solutions.append((exercise, []))
            kept.append(nbformat.v4.new_markdown_cell(
                f'*Solution: page \\pageref{{sol:{exercise}}}.*'))
        solutions[-1][1].append(unhide(cell))
    nb.cells = kept
    return solutions


def read_index_terms():
    """The bold terms, the headings and the functions of index-terms.txt,
    with their entries."""
    terms, headings, functions, table = {}, {}, {}, None
    for line in INDEX_TERMS.read_text().splitlines():
        if line.startswith('## '):
            table = {'## Headings': headings, '## Functions': functions}.get(line, terms)
        elif '=>' in line and not line.startswith('#'):
            key, entry = (x.strip() for x in line.split('=>'))
            table[key] = entry
    return terms, headings, functions


def add_index(nb, terms, headings, functions):
    """Index a chapter: the bold terms and the headings listed in
    index-terms.txt, after the term or the heading, the exercise titles, and
    the functions defined in the code cells that index-terms.txt does not
    skip, in a raw cell before the code.  Entries from the exercises, their
    text and their stubs, get their page numbers in italics."""
    def entry(e, page=''):
        return '' if e == '-' else f'\\index{{{e}{page}}}'

    def lookup(key, what):
        if key not in terms:
            print(f'  index: {what} not in index-terms.txt: {key!r}')
        return terms.get(key, '-')

    def bold(page):
        def sub(m):
            if LABEL.match(m.group(1)):                 # Theorem, Input, ...
                return m.group(0)
            key = m.group(1).strip().lower().rstrip('.:')
            return m.group(0) + entry(lookup(key, 'bold term'), page)
        return sub

    def title(m):                                       # Exercise n.m (Title)
        key = m.group(1).strip().lower()
        return m.group(0) + entry(lookup(key, 'exercise title'), '|textit')

    def heading(m):
        e = entry(headings.get(m.group(1).strip().lower(), '-'))
        return m.group(0) + ('\n' + e if e else '')

    def function(f, page=''):
        key = f.replace('!', '"!')                      # makeindex quotes "!"
        tt = key.replace('_', '\\_')
        return f'\\index{{{key}@\\texttt{{{tt}}}{page}}}'

    cells = []
    for cell in nb.cells:
        if cell.cell_type == 'markdown':
            if EXERCISE.match(cell.source):
                source = BOLD.sub(bold('|textit'), cell.source)
                cell.source = EXERCISE_TITLE.sub(title, source)
            else:
                cell.source = HEADING.sub(heading, BOLD.sub(bold(''), cell.source))
        if cell.cell_type == 'code':
            stub = '# your code here' in cell.source      # an exercise asks for it
            names = dict.fromkeys(a or b for a, b in FUNCTION.findall(cell.source))
            for f in names:
                if f not in functions:
                    print(f'  index: function not in index-terms.txt: {f!r}')
            names = [f for f in names if functions.get(f) != '-']
            if names:
                cells.append(nbformat.v4.new_raw_cell(
                    ''.join(function(f, '|textit' if stub else '') for f in names),
                    metadata={'raw_mimetype': 'text/latex'}))
        cells.append(cell)
    nb.cells = cells


def fix_markdown(nb):
    """Adjust the markdown for print.

    - A small julia logo in the tip boxes (pandoc would drop the <img>).
    - Images on consecutive lines form one paragraph, and so sit side by
      side, which is too wide for the page: give each its own paragraph.
    - A linked image alone on its line is not a figure for pandoc, and so sits
      flush left without a caption: make it a figure, with the link in the caption.
    """
    for cell in nb.cells:
        if cell.cell_type == 'markdown':
            cell.source = JULIA_LOGO.sub('![](images/julia.png){width=0.6cm}', cell.source)
            cell.source = IMAGE_LINE.sub(r'\1\n\n', cell.source)
            cell.source = LINKED_IMAGE.sub(r'![[\1](\3)](\2)', cell.source)


def fix_outputs(nb):
    """Make the outputs printable.

    - Drop SVG where a PNG exists: nbconvert prefers SVG for LaTeX, but
      converting it needs inkscape.  The graph plots come with both.
    - Turn an SVG without a PNG into one, by ImageMagick: the pictures of
      OrbitAl's d3 graphs (a D3Graph shows a page in the notebook, and an
      SVG for LaTeX).
    - Julia elides long matrices with a vertical ellipsis, which the
      monospace font lacks: use a colon.
    """
    for cell in nb.cells:
        for out in cell.get('outputs', []):
            data = out.get('data', {})
            if 'image/png' in data:
                data.pop('image/svg+xml', None)
            elif 'image/svg+xml' in data:
                data['image/png'] = svg_to_png(data.pop('image/svg+xml'))
            if 'text/plain' in data:
                data['text/plain'] = data['text/plain'].replace('⋮', ':')
            if 'text' in out:
                out['text'] = out['text'].replace('⋮', ':')


def svg_to_png(svg):
    """A PNG of an SVG picture, base64 encoded, trimmed to the drawing with a
    white border.  The nodes of a d3 graph (circles of class "node") are
    counted into the PNG's metadata, for graph_width."""
    if isinstance(svg, list):
        svg = ''.join(svg)
    png = subprocess.run(['convert', '-density', '150', 'svg:-', '-trim',
                          '+repage', '-bordercolor', 'white', '-border', '20',
                          'png:-'], input=svg.encode(), capture_output=True,
                         check=True).stdout
    info = PngImagePlugin.PngInfo()
    info.add_text('nodes', str(svg.count('class="node"')))
    out = io.BytesIO()
    Image.open(io.BytesIO(png)).save(out, 'PNG', pnginfo=info)
    return base64.b64encode(out.getvalue()).decode()


def solutions_notebook(chapters, metadata):
    """The appendix, as one more notebook: a section per chapter."""
    cells = [nbformat.v4.new_markdown_cell('# Solutions')]
    for title, solutions in chapters:
        if not solutions:
            continue
        cells.append(nbformat.v4.new_markdown_cell(f'## {title}'))
        for exercise, sol_cells in solutions:
            cells.append(nbformat.v4.new_markdown_cell(
                f'### Exercise {exercise}\n\n\\label{{sol:{exercise}}} '
                f'*Exercise: page \\pageref{{ex:{exercise}}}.*'))
            cells.extend(sol_cells)
    nb = nbformat.v4.new_notebook(cells=cells)
    nb.metadata = deepcopy(metadata)
    return nb


def graph_width(png):
    """The width of a graph plot, as a fraction of the line width: about 1/3
    for a few nodes, growing with the square root of the number of nodes, up
    to 0.9 (nbconvert's default for every figure).  The nodes are the
    turquoise discs that GraphPlot draws; count them.  A d3 graph's picture
    (marked by its count, from svg_to_png) is drawn at a fixed scale: keep
    it, with 600 pixels of the SVG, 600 * 150/96 of the PNG, at 0.9."""
    image = Image.open(io.BytesIO(png))
    if 'nodes' in image.info:
        return min(0.9, 0.9 * image.width / (600 * 150 / 96))
    a = np.asarray(image.convert('RGB')).astype(int)
    turquoise = (abs(a[..., 0] - 64) < 40) & (abs(a[..., 1] - 224) < 40) & (abs(a[..., 2] - 208) < 40)
    labels, n = ndimage.label(turquoise)
    nodes = int((ndimage.sum(turquoise, labels, range(1, n + 1)) >= 4).sum())
    return None if nodes == 0 else min(0.9, 0.25 + 0.05 * nodes ** 0.5)


# ── LaTeX helpers (as in CS2101) ──────────────────────────────────────────────
def extract_preamble(tex):
    return tex[:tex.find(r'\begin{document}')].rstrip()

def extract_body(tex):
    m = re.search(r'\\begin\{document\}(.*?)\\end\{document\}', tex, re.DOTALL)
    return re.sub(r'^\\maketitle\s*\n?', '', m.group(1).strip(), flags=re.MULTILINE)

def adapt_preamble(preamble):
    """article -> book; drop the per-notebook title, author and date."""
    preamble = re.sub(r'\\documentclass(\[.*?\])?\{article\}',
                      r'\\documentclass\1{book}\n\\usepackage[noautomatic]{imakeidx}\n\\makeindex[intoc]',
                      preamble)
    return re.sub(r'\\(title|author|date)\{[^}]*\}\n?', '', preamble)

def demote_headings(body):
    """section -> chapter, subsection -> section, subsubsection -> subsection."""
    mapping = {'subsubsection': 'subsection', 'subsection': 'section', 'section': 'chapter'}
    return re.sub(r'\\(subsubsection|subsection|section)(\*?)\{',
                  lambda m: '\\' + mapping[m.group(1)] + m.group(2) + '{', body)


# ── main ──────────────────────────────────────────────────────────────────────
def main():
    BUILD.mkdir(exist_ok=True)
    images = BUILD / 'images'
    if images.exists():
        shutil.rmtree(images)
    shutil.copytree(NB_DIR / 'images', images)

    exporter = LatexExporter(extra_template_basedirs=[str(TEMPLATE_DIR)],
                             template_name=TEMPLATE_NAME)
    exporter.environment.filters['convert_pandoc'] = _convert_pandoc

    def to_latex(nb, name):
        tex, resources = exporter.from_notebook_node(nb)
        # nbconvert names output figures by cell index alone: prefix them with
        # the notebook name, so that the chapters don't overwrite each other's.
        for fname, data in resources.get('outputs', {}).items():
            unique = f'{name}_{fname}'
            (BUILD / unique).write_bytes(data)
            tex = tex.replace('{' + fname + '}', '{' + unique + '}')
            # a graph plot only as wide as its number of nodes needs
            width = graph_width(data) if fname.endswith('.png') else None
            if width:
                tex = tex.replace(r'\adjustimage{max size={0.9\linewidth}{0.9\paperheight}}{' + unique + '}',
                                  r'\adjustimage{max size={' + f'{width:.2f}' + r'\linewidth}{0.9\paperheight}}{' + unique + '}')
        # pandoc labels each heading after its text, so "Setup" or "Exercises"
        # would be defined once per chapter: prefix them with the notebook name.
        # (Only the sol: and ex: labels are referred to across notebooks.)
        tex = re.sub(r'\\(?:label|ref)\{(?!sol:|ex:)|\\hyperref\[(?!sol:|ex:)',
                     lambda m: m.group(0) + name + ':', tex)
        return tex

    print(f'[nb2book] {PREFACE}', flush=True)
    nb = nbformat.read(NB_DIR / f'{PREFACE}.ipynb', as_version=4)
    fix_markdown(nb)
    tex = to_latex(nb, PREFACE)
    # In \frontmatter the chapter is unnumbered, but its sections are not:
    # star them, or they come out as 0.1, 0.2, ...
    preface = re.sub(r'\\section\{', r'\\section*{', demote_headings(extract_body(tex)))

    terms, headings, functions = read_index_terms()
    preamble, bodies, appendix, metadata = None, [], [], None
    for name in CHAPTERS:
        print(f'[nb2book] {name}', flush=True)
        nb = nbformat.read(NB_DIR / f'{name}.ipynb', as_version=4)
        print('  executing ...', flush=True)
        ExecutePreprocessor(timeout=CELL_TIMEOUT).preprocess(
            nb, {'metadata': {'path': str(NB_DIR)}})
        fix_outputs(nb)
        title = chapter_title(nb)
        appendix.append((title, split_solutions(nb)))
        add_index(nb, terms, headings, functions)
        fix_markdown(nb)
        metadata = metadata or nb.metadata
        print('  exporting to LaTeX ...', flush=True)
        tex = to_latex(nb, name)
        preamble = preamble or extract_preamble(tex)
        bodies.append(demote_headings(extract_body(tex)))

    print('[nb2book] solutions', flush=True)
    sol = solutions_notebook(appendix, metadata)
    fix_markdown(sol)
    bodies.append('\\appendix')
    bodies.append(demote_headings(extract_body(to_latex(sol, 'solutions'))))

    print('[nb2book] assembling book.tex ...', flush=True)
    (BUILD / 'book.tex').write_text('\n'.join([
        adapt_preamble(preamble),
        f'\\title{{{TITLE}\\\\[1ex] \\large {SUBTITLE}}}',
        f'\\author{{{AUTHOR}}}',
        # the BFS T-shirt below the author, cropped to the shirt
        '\\date{\\vspace{1cm}\\includegraphics[width=0.7\\textwidth, trim=40 215 45 60, clip]{images/shirtbfs.pdf}}',
        '',
        '\\begin{document}',
        '\\frontmatter',
        '\\maketitle',
        '\\tableofcontents',
        '',
        preface,
        '',
        '\\mainmatter',
        '\n\n'.join(bodies),
        '',
        '\\printindex',
        '\\end{document}',
    ]))

    # Three passes: the table of contents and the \pageref's need the .aux
    # file, and the index, made by makeindex after the first pass, adds pages.
    for n in (1, 2, 3):
        print(f'[nb2book] xelatex pass {n} ...', flush=True)
        r = subprocess.run(['xelatex', '-interaction=nonstopmode', 'book.tex'],
                           cwd=BUILD, capture_output=True, text=True)
        if r.returncode != 0:
            print(r.stdout[-3000:])
            raise SystemExit('[nb2book] xelatex failed -- see output above')
        if n == 1:
            print('[nb2book] makeindex ...', flush=True)
            r = subprocess.run(['makeindex', '-q', 'book.idx'],
                               cwd=BUILD, capture_output=True, text=True)
            if r.returncode != 0:
                print(r.stderr)
                raise SystemExit('[nb2book] makeindex failed -- see output above')

    OUTPUT.parent.mkdir(exist_ok=True)
    shutil.copy(BUILD / 'book.pdf', OUTPUT)
    print(f'[nb2book] done -> {OUTPUT.relative_to(ROOT)}', flush=True)


if __name__ == '__main__':
    main()

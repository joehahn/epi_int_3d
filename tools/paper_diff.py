"""The paper's changes since an earlier version, marked up for review (latexdiff: deletions red, additions blue).

The paper is kept out of git from 26 December 2026, so its earlier versions are dated copies in paper/old/ (git-ignored).
Save one before each round of edits. Writes paper/diff/epi_int_3d_diff.pdf (git-ignored) and prints the pages that carry
changes, so the author reviews those pages rather than the whole paper. Needs latexdiff (brew install latexdiff) and tectonic.

Run:  uv run python tools/paper_diff.py --save <label>     saves paper/old/<date>_<label>.tex, never overwriting one
      uv run python tools/paper_diff.py [version]          a .tex file, or a git revision up to 842ed3e, the last with the
                                                           paper (default: the newest copy in paper/old/)
"""
import datetime
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
PAPER = REPO/'paper'
OUT = PAPER/'diff'
#latexdiff brackets every change with \DIF{add,del}begin ... \DIF{add,del}end; make each write "b" or "e" and its
#page number (expanded when the page ships out) to epi_int_3d_diff.difpages
PAGE_HOOKS = r'''\newwrite\difpages \immediate\openout\difpages=\jobname.difpages
''' + ''.join(r'''\let\DIF%(k)sOrig\DIF%(k)s \renewcommand{\DIF%(k)s}{%(lv)s\DIF%(k)sOrig\write\difpages{%(c)s\thepage}}
''' % dict(k=k, c=k[3], lv=r'\leavevmode' if k.endswith('begin') else '') for k in ['addbegin', 'addend', 'delbegin', 'delend'])
#(\leavevmode: a change that starts a paragraph would otherwise strike out text in vertical mode, which TeX refuses)


def changed_pages(log):
    """The pages spanned by the changes, from the begin/end page numbers that PAGE_HOOKS writes."""
    pages, start = set(), None
    for mark in (log.read_text().split() if log.exists() else []):
        if mark[0] == 'b':
            start = int(mark[1:])
        elif start is not None:
            pages.update(range(start, int(mark[1:]) + 1))
            start = None
    return sorted(pages)


def main():
    old_folder = PAPER/'old'
    if len(sys.argv) > 1 and sys.argv[1] == '--save':
        if len(sys.argv) != 3:
            sys.exit('usage: paper_diff.py --save <label>')
        old_folder.mkdir(exist_ok=True)
        copy = old_folder/f'{datetime.date.today().isoformat()}_{sys.argv[2]}.tex'
        if copy.exists():
            sys.exit(f'{copy} exists already: choose another label')
        shutil.copy(PAPER/'epi_int_3d.tex', copy)
        print('saved', copy)
        return
    copies = sorted(old_folder.glob('*.tex'), key=lambda f: f.stat().st_mtime)
    if len(sys.argv) < 2 and not copies:
        sys.exit('no copies in paper/old/: name a version')
    rev = sys.argv[1] if len(sys.argv) > 1 else str(copies[-1])
    if shutil.which('latexdiff') is None:
        sys.exit('latexdiff not found: brew install latexdiff')
    OUT.mkdir(exist_ok=True)
    old = OUT/'old.tex'
    if rev.endswith('.tex'):
        old.write_text(Path(rev).read_text())
    else:
        old.write_text(subprocess.run(['git', 'show', f'{rev}:paper/epi_int_3d.tex'], cwd=REPO, check=True,
                                      capture_output=True, text=True).stdout)
    diff = subprocess.run(['latexdiff', '--math-markup=whole', '--type=UNDERLINE', '--graphics-markup=none',
                           str(old), str(PAPER/'epi_int_3d.tex')], check=True, capture_output=True,
                          text=True).stdout
    diff = diff.replace(r'\begin{document}', PAGE_HOOKS + r'\begin{document}', 1)
    tex = OUT/'epi_int_3d_diff.tex'
    tex.write_text(diff)
    for f in ['aastex702.cls', 'aasjournalv7.bst', 'epi_int_3d.bib']:
        shutil.copy(PAPER/f, OUT/f)
    for folder in ['figures', 'numbers']:                              #the figures and the number macros the paper \inputs
        link = OUT/folder
        if link.is_symlink() or link.exists():
            link.unlink()
        link.symlink_to(PAPER/folder)
    (OUT/'epi_int_3d_diff.difpages').unlink(missing_ok=True)          #an earlier run's, which TeX leaves if there are no changes
    run = subprocess.run(['tectonic', '--keep-intermediates', tex.name], cwd=OUT, capture_output=True, text=True)
    pdf = OUT/'epi_int_3d_diff.pdf'
    if run.returncode != 0 or not pdf.exists():
        print(run.stderr[-3000:])
        sys.exit('tectonic failed on the marked-up paper')
    print('wrote', pdf)
    pages = changed_pages(OUT/'epi_int_3d_diff.difpages')
    print('pages with changes since', rev + ':', ', '.join(map(str, pages)) if pages else 'none found')


if __name__ == '__main__':
    main()

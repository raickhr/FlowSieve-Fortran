# Configuration file for the Sphinx documentation builder.

from pathlib import Path
from shutil import copyfile, copytree

# -- Project information -----------------------------------------------------

project = 'FlowSieve-Fortran'
copyright = '2025–2026, FlowSieve-Fortran contributors'
author = 'FlowSieve-Fortran contributors'
release = '0.0.0'

# -- General configuration ---------------------------------------------------

extensions = [
    'myst_parser',
]

# Resolve Markdown links to sections in other guides as well as on GitHub.
myst_heading_anchors = 3

exclude_patterns = []

# Support both reStructuredText and Markdown files
source_suffix = {
    '.rst': 'restructuredtext',
    '.md': 'markdown',
}

# -- Options for HTML output -------------------------------------------------

html_theme = 'sphinx_rtd_theme'
html_static_path = ['_static']
html_css_files = ['flowsieve.css']


def copy_stellar_report(app, exception):
    """Keep the report's layout and relative image links outside the theme."""
    if exception is not None or app.builder.name != 'html':
        return
    paper = Path(app.srcdir).parent / 'reports' / 'stellar-3088163' / 'paper'
    target = Path(app.outdir) / 'stellar'
    target.mkdir(exist_ok=True)
    copyfile(paper / 'FlowSieve-Stellar.html', target / 'FlowSieve-Stellar.html')
    copytree(paper / 'figures', target / 'figures', dirs_exist_ok=True)


def setup(app):
    app.connect('build-finished', copy_stellar_report)

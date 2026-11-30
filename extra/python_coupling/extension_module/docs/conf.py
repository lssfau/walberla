#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
import os

sys.path.append(os.path.abspath('.'))

html_theme = 'sphinx_rtd_theme'


extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.intersphinx',
    'sphinx.ext.mathjax',
    'doxylink',
]

doxylink_baseurl = "http://www.walberla.net/doxygen"

source_suffix = '.rst'
master_doc = 'index'

project = 'waLBerla'
copyright = '2020, LSS waLBerla Team'

version = ''
release = ''

# The name of the Pygments (syntax highlighting) style to use.
pygments_style = 'sphinx'

htmlhelp_basename = 'waLBerladoc'

intersphinx_mapping = {
    "python": ("https://docs.python.org/", None),
    "numpy": ("https://numpy.org/doc/stable/", None),
    "scipy": ("https://docs.scipy.org/doc/scipy/", None),
    "matplotlib": ("https://matplotlib.org/", None),
}

#-------------------------------------------------------------------------------

# This file is part of code_saturne, a general-purpose CFD tool.
#
# Copyright (C) 1998-2026 EDF S.A.
#
# This program is free software; you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free Software
# Foundation; either version 2 of the License, or (at your option) any later
# version.
#
# This program is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
# FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
# details.
#
# You should have received a copy of the GNU General Public License along with
# this program; if not, write to the Free Software Foundation, Inc., 51 Franklin
# Street, Fifth Floor, Boston, MA 02110-1301, USA.

#-------------------------------------------------------------------------------

import importlib.util
import os

#-------------------------------------------------------------------------------
# Project information (values passed by doc/sphinx/Makefile)
#-------------------------------------------------------------------------------

project = os.environ.get("package_name", "code_saturne")
version = os.environ.get("package_version", "")
release = version
copyright = "1998-2026, EDF S.A."

#-------------------------------------------------------------------------------
# Extensions
#-------------------------------------------------------------------------------

# MyST is always required: the section pages are written in Markdown.

extensions = ['myst_parser']
myst_enable_extensions = ['colon_fence']

source_suffix = {
    '.rst': 'restructuredtext',
    '.md': 'markdown',
}

# Breathe is only used when the Doxygen XML output is available.

builddir = os.environ.get("builddir", "")
doxygen_xml = os.path.join(builddir, "doc", "doxygen", "src", "xml")
have_doxygen_xml = bool(builddir) \
    and os.path.isfile(os.path.join(doxygen_xml, "index.xml"))

if have_doxygen_xml:
    extensions.append('breathe')
    breathe_projects = {"code_saturne": doxygen_xml}
    breathe_default_project = "code_saturne"
    breathe_default_members = ('members',)
else:
    print("Warning: Doxygen XML not found (builddir=\"%s\")." % builddir)
    print("         Building documentation without the C/C++ API reference.")

# Attributes used in declarations which the C++ domain must ignore.

cpp_id_attributes = ['__host__', '__device__', '__global__',
                     'CS_F_HOST', 'CS_F_DEVICE', 'CS_F_HOST_DEVICE']

#-------------------------------------------------------------------------------
# Sources
#-------------------------------------------------------------------------------

root_doc = 'index'

exclude_patterns = ['_build', 'html', '.doctrees', 'Thumbs.db', '.DS_Store']

#-------------------------------------------------------------------------------
# HTML output
#-------------------------------------------------------------------------------

if importlib.util.find_spec("sphinx_rtd_theme") is not None:
    html_theme = 'sphinx_rtd_theme'
else:
    html_theme = 'alabaster'

html_title = "%s %s documentation" % (project, version) if version \
    else "%s documentation" % project

nitpicky = False

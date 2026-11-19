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

"""
Generate one .rst file per documented Doxygen compound in <sphinx_src>/api,
and an api/index.rst listing the ones not already referenced by a section.

Usage:
    python3 generate_rst.py <doxygen_xml_dir> <sphinx_src_dir>
"""

import os
import re
import sys
import xml.etree.ElementTree as ET

#-------------------------------------------------------------------------------

# Implementation files are skipped when a header with the same base name
# exists, as Doxygen merges their documentation into the header.

_impl_ext = ('.c', '.cpp', '.cxx', '.cu')
_header_ext = ('.h', '.hpp', '.hxx', '.cuh')
_doc_ext = ('.md', '.dox', '.txt')

# Compounds for which the Sphinx C++ domain fails when resolving references
# (assertion on a missing parent symbol, as cs_math_hip.h redeclares the
# cs_math.h functions).

_excluded = ('cs__math_8h', 'cs__math_8cpp', 'cs__math__hip_8h')

_kinds = {
    'page':   ('Pages', 'doxygenpage', ':content-only:'),
    'file':   ('Files', 'doxygenfile', None),
    'class':  ('Classes', 'doxygenclass', ':members:'),
    'struct': ('Structures', 'doxygenstruct', ':members:'),
    'union':  ('Unions', 'doxygenunion', None),
}

#-------------------------------------------------------------------------------

def read_compound(xml_path):
    """
    Return (kind, name, title, subpages) for a Doxygen compound XML file,
    or None.
    """
    root = ET.parse(xml_path).getroot()
    compounddef = root.find('compounddef')
    if compounddef is None:
        return None
    kind = compounddef.get('kind')
    name = compounddef.findtext('compoundname')
    if kind not in _kinds or not name:
        return None
    # Documentation sources (Markdown, .dox) are rendered through their pages
    if kind == 'file' and name.endswith(_doc_ext):
        return None
    # Skip empty pages, such as wrappers Doxygen creates for Markdown files
    # whose content is defined in a \page command.
    if kind == 'page':
        desc = compounddef.find('detaileddescription')
        if desc is None or not ''.join(desc.itertext()).strip():
            return None
    title = (compounddef.findtext('title') or '').strip() or name
    subpages = [p.get('refid') for p in compounddef.findall('innerpage')]
    return kind, name, title, subpages


def referenced_api_docs(sphinx_src):
    """
    Return the set of api/<doc> entries already listed in section files.
    """
    refs = set()
    for f in os.listdir(sphinx_src):
        if f.endswith(('.md', '.rst')):
            with open(os.path.join(sphinx_src, f), encoding='utf-8') as s:
                refs.update(re.findall(r'^\s*api/(\S+)\s*$', s.read(), re.M))
    return refs


def rst_title(text, char='='):
    return text + '\n' + char * len(text) + '\n\n'


def write_if_changed(path, content):
    """
    Write a file only if its content changed, so that Sphinx
    rebuilds only the modified pages.
    """
    if os.path.isfile(path):
        with open(path, encoding='utf-8') as f:
            if f.read() == content:
                return
    with open(path, 'w', encoding='utf-8') as f:
        f.write(content)

#-------------------------------------------------------------------------------

def main(xml_dir, sphinx_src):

    if not os.path.isfile(os.path.join(xml_dir, 'index.xml')):
        raise SystemExit('Doxygen XML not found in ' + xml_dir)

    # Read all compounds

    compounds = {}
    for f in sorted(os.listdir(xml_dir)):
        if not f.endswith('.xml') or f in ('index.xml', 'Doxyfile.xml'):
            continue
        try:
            c = read_compound(os.path.join(xml_dir, f))
        except ET.ParseError as e:
            print('Warning: could not parse %s: %s' % (f, e))
            continue
        if c is not None and f[:-4] not in _excluded:
            compounds[f[:-4]] = c

    headers = set(os.path.splitext(name)[0]
                  for kind, name, title, subpages in compounds.values()
                  if kind == 'file' and name.endswith(_header_ext))

    api_dir = os.path.join(sphinx_src, 'api')
    os.makedirs(api_dir, exist_ok=True)

    generated = {}
    for doc, (kind, name, title, subpages) in compounds.items():
        if kind == 'file':
            base, ext = os.path.splitext(name)
            if ext in _impl_ext and base in headers:
                continue
        directive, option = _kinds[kind][1:]
        content = rst_title(title) \
            + '.. %s:: %s\n' % (directive, name) \
            + '   :project: code_saturne\n'
        if option:
            content += '   %s\n' % option
        # Pages defined with \subpage are placed under their parent page
        # in the navigation, as in the Doxygen documentation.
        children = [c for c in subpages if c in compounds and c != doc]
        if children:
            content += '\n.. toctree::\n   :hidden:\n\n'
            content += ''.join('   %s\n' % c for c in children)
        write_if_changed(os.path.join(api_dir, doc + '.rst'), content)
        generated[doc] = (kind, title)

    # Remove pages of sources which no longer exist

    for f in os.listdir(api_dir):
        if f.endswith('.rst') and f[:-4] not in generated and f != 'index.rst':
            os.remove(os.path.join(api_dir, f))

    # Index of pages not already placed in a section (directly or as
    # subpages of a page placed in a section), grouped by kind

    in_sections = referenced_api_docs(sphinx_src)
    placed = set()
    stack = list(in_sections)
    while stack:
        doc = stack.pop()
        if doc in placed:
            continue
        placed.add(doc)
        if doc in compounds:
            stack.extend(compounds[doc][3])

    idx = rst_title('Index of documented sources')
    for kind, (caption, d, o) in _kinds.items():
        docs = sorted((title.lower(), doc)
                      for doc, (k, title) in generated.items()
                      if k == kind and doc not in placed)
        if not docs:
            continue
        idx += '.. toctree::\n   :maxdepth: 1\n'
        idx += '   :caption: %s\n\n' % caption
        for t, doc in docs:
            idx += '   %s\n' % doc
        idx += '\n'
    write_if_changed(os.path.join(api_dir, 'index.rst'), idx)

    missing = sorted(in_sections - set(generated) - {'index'})
    for doc in missing:
        print('Warning: section references api/%s, not found in Doxygen XML'
              % doc)

    print('%d RST files generated in %s' % (len(generated), api_dir))

#-------------------------------------------------------------------------------

if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2])

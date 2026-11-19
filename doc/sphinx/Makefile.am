## Process this file with automake to produce Makefile.in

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

SPHINX_SECTIONS = \
section_api.md \
section_bpg.md \
section_bug_report.md \
section_developer_guide.md \
section_general_information.md \
section_general_principles.md \
section_installation.md \
section_model.md \
section_running_computations.md \
section_setting_up.md \
section_source_code.md \
section_user_examples.md

EXTRA_DIST = conf.py generate_rst.py index.rst $(SPHINX_SECTIONS)

# The Sphinx sources are assembled in a "source" subdirectory of the build
# directory (Markdown sections, API pages generated from the Doxygen XML
# output, model rules pages generated from the data_model XML files),
# so that in-tree and out-of-tree builds behave the same way.

if HAVE_SPHINX

SPHINX_SRC = source
DOXYGEN_XML = $(top_builddir)/doc/doxygen/src/xml

# Number of parallel jobs for a full build. Each Breathe worker may use
# several GB of memory. Incremental builds are serial, as parallel reading
# sends the whole (large) environment back from each worker.
SPHINXJOBS = 4

# Extra sphinx-build options (may override the number of jobs)
SPHINXOPTS =

SPHINXCMD = builddir="$(abs_top_builddir)" \
  package_name="$(PACKAGE_NAME)" package_version="$(cs_version_short)" \
  "$(SPHINXBUILD)"

sphinx-src:
	@if test ! -f "$(DOXYGEN_XML)/index.xml"; then \
	  if test "$(cs_have_doxygen)" = "yes"; then \
	    echo "Doxygen XML not found, running Doxygen first..."; \
	    (cd $(top_builddir)/doc/doxygen && $(MAKE) $(AM_MAKEFLAGS) doxygen) \
	      || exit 1; \
	  else \
	    echo "Doxygen not available: building without the API reference."; \
	  fi; \
	fi
	$(MKDIR_P) $(SPHINX_SRC)
	for f in index.rst $(SPHINX_SECTIONS); do \
	  cmp -s $(srcdir)/$$f $(SPHINX_SRC)/$$f \
	    || cp $(srcdir)/$$f $(SPHINX_SRC)/ || exit 1; \
	done
	if test -f "$(DOXYGEN_XML)/index.xml"; then \
	  $(PYTHON) $(srcdir)/generate_rst.py $(DOXYGEN_XML) $(SPHINX_SRC); \
	fi
	$(PYTHON) $(top_srcdir)/data_model/docs/generate_doc.py \
	  $(SPHINX_SRC)/model > /dev/null

sphinx: sphinx-src
	@echo "Generating Sphinx documentation..."
	@if test -f .doctrees/environment.pickle; then jobs=1; \
	else jobs=$(SPHINXJOBS); fi; \
	$(SPHINXCMD) -b html -j $$jobs $(SPHINXOPTS) -c $(srcdir) -d .doctrees \
	  -w sphinx-warnings.log $(SPHINX_SRC) html 2> sphinx-errors.log \
	  || { tail -n 30 sphinx-errors.log; exit 1; }
	@echo "Sphinx documentation generated in $(abs_builddir)/html"
	@echo "Warnings are listed in $(abs_builddir)/sphinx-warnings.log"

html-local: sphinx

.PHONY: sphinx sphinx-src

clean-local:
	rm -rf $(SPHINX_SRC) html .doctrees sphinx-warnings.log sphinx-errors.log

# Generate the documentation at dist stage so that users do not need
# Sphinx (and Doxygen) to install it.

dist-hook: html
	\cp -R html $(distdir)/

endif

# HTML documentation shipped in a distribution tarball

install-data-local:
	if test -d $(srcdir)/html; then \
	  $(MKDIR_P) "$(DESTDIR)$(htmldir)/sphinx"; \
	  \cp -R $(srcdir)/html/. $(DESTDIR)$(htmldir)/sphinx/ ;\
	fi

install-html-local:
	if test -d html; then \
	  $(MKDIR_P) "$(DESTDIR)$(htmldir)/sphinx"; \
	  \cp -R html/. $(DESTDIR)$(htmldir)/sphinx/ ;\
	fi

uninstall-local:
	-rm -rf $(DESTDIR)$(htmldir)/sphinx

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

# Model rules XML files
modelrulesdir = $(pkgdatadir)/model
dist_modelrules_DATA = \
TurbulenceRules.xml \
ThermalRules.xml \
TimeSteppingRules.xml \
BoundaryConditionsRules.xml \
FieldsRules.xml \
TurbulentFluxRules.xml \
LagrangianRules.xml \
ElectricalRules.xml

# Sources of the model rules documentation, generated as part of the
# Sphinx documentation (see doc/sphinx/Makefile.am)

EXTRA_DIST = \
docs/conf.py \
docs/generate_doc.py \
docs/requirements.txt \
docs/setup_docs.sh

# -*- coding: utf-8 -*-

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
This module contains the following classes and function:
- BodyForcesView
"""

#-------------------------------------------------------------------------------
# Library modules import
#-------------------------------------------------------------------------------

import logging

#-------------------------------------------------------------------------------
# Third-party modules
#-------------------------------------------------------------------------------

from code_saturne.gui.base.QtCore    import *
from code_saturne.gui.base.QtGui     import *
from code_saturne.gui.base.QtWidgets import *

#-------------------------------------------------------------------------------
# Application modules import
#-------------------------------------------------------------------------------

from code_saturne.model.Common import GuiParam
from code_saturne.model.NotebookModel import NotebookModel
from code_saturne.gui.case.BodyForcesForm import Ui_BodyForcesForm
from code_saturne.model.BodyForcesModel import BodyForcesModel
from code_saturne.model.CoriolisSourceTermsModel import CoriolisSourceTermsModel

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("BodyForcesView")
log.setLevel(GuiParam.DEBUG)

#-------------------------------------------------------------------------------
# Main class
#-------------------------------------------------------------------------------

class BodyForcesView(QWidget, Ui_BodyForcesForm):
    """
    Class to open the Body Forces (gravity) Page.
    """

    def __init__(self, parent, case):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_BodyForcesForm.__init__(self)
        self.setupUi(self)

        self.case = case

        self.notebook = NotebookModel(self.case)
        self.case.undoStopGlobal()

        self.gmdl = BodyForcesModel(self.case)
        self.cmdl = None

        if case.xmlRootNode().tagName != "NEPTUNE_CFD_GUI":
            node_pm = self.case.xmlGetNode('thermophysical_models')
            if node_pm:
                node = node_pm.xmlGetNode('groundwater_model',  'model')
                if not node or node['model'] == 'off':
                    self.cmdl = CoriolisSourceTermsModel(self.case)
        if self.cmdl is None:
            self.groupBoxCoriolis.hide()

        self.lineEditX.configure('real')
        self.lineEditX.setNotebookModel(self.notebook)
        gravity_default = self.gmdl.defaultBodyForcesValues()['gravity']
        self.lineEditX.bind(lambda: self.gmdl.getGravity(self.gmdl.nodes[0]),
                            lambda v: self.gmdl.setGravity('gravity_x', v),
                            default=gravity_default)
        self.lineEditY.configure('real')
        self.lineEditY.setNotebookModel(self.notebook)
        self.lineEditY.bind(lambda: self.gmdl.getGravity(self.gmdl.nodes[1]),
                            lambda v: self.gmdl.setGravity('gravity_y', v),
                            default=gravity_default)
        self.lineEditZ.configure('real')
        self.lineEditZ.setNotebookModel(self.notebook)
        self.lineEditZ.bind(lambda: self.gmdl.getGravity(self.gmdl.nodes[2]),
                            lambda v: self.gmdl.setGravity('gravity_z', v),
                            default=gravity_default)

        # Initialization

        self.lineEditX.refresh()
        self.lineEditY.refresh()
        self.lineEditZ.refresh()

        # Coriolis source terms view

        if self.cmdl:

            self.lineEditOMEGAX.configure('real')
            self.lineEditOMEGAX.setNotebookModel(self.notebook)
            omega_default \
                = self.cmdl.defaultCoriolisSourceTermsValues()['omega']
            self.lineEditOMEGAX.bind(
                lambda: self.cmdl.getOmega(self.cmdl.nodes[0]),
                lambda v: self.cmdl.setOmega('omega_x', v),
                default=omega_default)
            self.lineEditOMEGAY.configure('real')
            self.lineEditOMEGAY.setNotebookModel(self.notebook)
            self.lineEditOMEGAY.bind(
                lambda: self.cmdl.getOmega(self.cmdl.nodes[1]),
                lambda v: self.cmdl.setOmega('omega_y', v),
                default=omega_default)
            self.lineEditOMEGAZ.configure('real')
            self.lineEditOMEGAZ.setNotebookModel(self.notebook)
            self.lineEditOMEGAZ.bind(
                lambda: self.cmdl.getOmega(self.cmdl.nodes[2]),
                lambda v: self.cmdl.setOmega('omega_z', v),
                default=omega_default)

            # Initialization

            self.lineEditOMEGAX.refresh()
            self.lineEditOMEGAY.refresh()
            self.lineEditOMEGAZ.refresh()

        self.case.undoStartGlobal()


#-------------------------------------------------------------------------------
# Testing part
#-------------------------------------------------------------------------------

if __name__ == "__main__":
    pass

#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

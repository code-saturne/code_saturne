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
This module contains the following classes:
- BoundaryConditionsPressureView
"""

#-------------------------------------------------------------------------------
# Standard modules
#-------------------------------------------------------------------------------

import string, logging

#-------------------------------------------------------------------------------
# Third-party modules
#-------------------------------------------------------------------------------

from code_saturne.gui.base.QtCore    import *
from code_saturne.gui.base.QtGui     import *
from code_saturne.gui.base.QtWidgets import *

#-------------------------------------------------------------------------------
# Application modules import
#-------------------------------------------------------------------------------

from code_saturne.gui.case.BoundaryConditionsPressure import Ui_BoundaryConditionsPressure

from code_saturne.model.Common import GuiParam
from code_saturne.gui.base.QtPage import ComboModel
from code_saturne.model.NotebookModel import NotebookModel

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("BoundaryConditionsPressureView")
log.setLevel(GuiParam.DEBUG)

#-------------------------------------------------------------------------------
# Main class
#-------------------------------------------------------------------------------

class BoundaryConditionsPressureView(QWidget, Ui_BoundaryConditionsPressure) :
    """
    Boundary condition for energy
    """
    def __init__(self, parent):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_BoundaryConditionsPressure.__init__(self)
        self.setupUi(self)

        # The reference pressure may be given as a notebook variable
        self.lineEditPressure.configure('real')

        self.comboBoxPressureMode.activated[int].connect(self._slotChoicePressure)
        self._modelPressure = ComboModel(self.comboBoxPressureMode, 3, 1);


    def setup(self, case, fieldId = None):
        """
        Setup the widget
        """
        self.case = case
        self.__boundary = None
        self.lineEditPressure.setNotebookModel(NotebookModel(self.case))


    def showWidget(self, boundary):
        """
        Show the widget
        """
        self.__boundary = boundary

        self.lineEditPressure.show()
        self.lineEditPressure.bind(boundary.getReferencePressure,
                                   boundary.setReferencePressure,
                                   boundary.getReferencePressureNotebook,
                                   boundary.setReferencePressureNotebook)
        self.lineEditPressure.refresh()

        self._modelPressure.addItem(self.tr("Mean outlet pressure"), "dpdndtau")
        self._modelPressure.addItem(self.tr("Homogeneous outlet pressure"), "dirichlet")
        self._modelPressure.addItem(self.tr("Hydrostatic outlet pressure"), "hydrostatic")
        pressureChoice = self.__boundary.getPressureChoice()
        self._modelPressure.setItem(str_model=pressureChoice)

        self.show()


    def hideWidget(self):
        """
        Hide the widget
        """
        self.hide()


    @Slot(int)
    def _slotChoicePressure(self, idx):
        """
        Input choice of pressure boundary condition.
        """
        text = self.comboBoxPressureMode.currentText()
        p_choice = self._modelPressure.dicoV2M[str(text)]

        self.__boundary.setPressureChoice(p_choice)

#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

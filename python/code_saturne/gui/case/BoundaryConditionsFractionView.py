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
- BoundaryConditionsFractionView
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

from code_saturne.gui.case.BoundaryConditionsFraction import Ui_BoundaryConditionsFraction

from code_saturne.model.Common import GuiParam
from code_saturne.model.NotebookModel import NotebookModel
from code_saturne.gui.base.QtPage import ComboModel

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("BoundaryConditionsFractionView")
log.setLevel(GuiParam.DEBUG)

#-------------------------------------------------------------------------------
# Main class
#-------------------------------------------------------------------------------

class BoundaryConditionsFractionView(QWidget, Ui_BoundaryConditionsFraction) :
    """
    Boundary condition for energy
    """
    def __init__(self, parent):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_BoundaryConditionsFraction.__init__(self)
        self.setupUi(self)

        self.__modelFraction = ComboModel(self.comboBoxFraction, 2, 1)
        self.__modelFraction.addItem(self.tr("Imposed value"), 'dirichlet')
        self.__modelFraction.addItem(self.tr("Automatic value"), 'automatic')

        # Connections
        self.comboBoxFraction.activated[int].connect(self.__slotChoiceFraction)

        self.lineEditFraction.configure('real', min=0.0, max=1.0)
        self.lineEditFraction.bind(
            lambda: self.__boundary.getFraction(self.__currentField),
            lambda v: self.__boundary.setFraction(self.__currentField, v))


    def setup(self, case, fieldId):
        """
        Setup the widget
        """
        self.case = case
        self.notebook = NotebookModel(self.case)
        self.lineEditFraction.setNotebookModel(self.notebook)
        self.__boundary = None
        self.__currentField = fieldId


    def showWidget(self, boundary):
        """
        Show the widget
        """
        self.__boundary = boundary

        if self.__boundary.getNature() == "outlet":
            self.comboBoxFraction.show()
            mdl = boundary.getFractionChoice(self.__currentField)
            self.__modelFraction.setItem(str_model=mdl)
            if mdl == "dirichlet":
                self.lineEditFraction.show()
                self.lineEditFraction.refresh()
            elif mdl == "automatic":
                self.lineEditFraction.hide()
        else:
            self.comboBoxFraction.hide()
            self.lineEditFraction.show()
            self.lineEditFraction.refresh()
        self.show()


    def hideWidget(self):
        """
        Hide the widget
        """
        self.hide()


    @Slot(int)
    def __slotChoiceFraction(self, idx):
        """
        INPUT choice of method of calculation of fraction for outlet
        """
        text = self.comboBoxFraction.currentText()
        fraction_choice = self.__modelFraction.dicoV2M[str(text)]
        self.__boundary.setFractionChoice(self.__currentField, fraction_choice)

        if fraction_choice == "dirichlet":
            self.lineEditFraction.show()
            self.lineEditFraction.refresh()
        elif fraction_choice == "automatic":
            self.lineEditFraction.hide()


#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

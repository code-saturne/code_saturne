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
- BoundaryConditionsNonCondensableView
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

from code_saturne.gui.case.BoundaryConditionsNonCondensable import Ui_BoundaryConditionsNonCondensable

from code_saturne.model.Common import GuiParam
from code_saturne.model.NotebookModel import NotebookModel
from code_saturne.gui.base.QtPage import ComboModel

from code_saturne.model.NonCondensableModel import NonCondensableModel

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("BoundaryConditionsNonCondensableView")
log.setLevel(GuiParam.DEBUG)

#-------------------------------------------------------------------------------
# Main class
#-------------------------------------------------------------------------------

class BoundaryConditionsNonCondensableView(QWidget, Ui_BoundaryConditionsNonCondensable) :
    """
    Boundary condition for non condensable
    """
    def __init__(self, parent):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_BoundaryConditionsNonCondensable.__init__(self)
        self.setupUi(self)

        # Connections
        self.comboBoxNonCondensable.activated[int].connect(self.__slotChoiceNonCondensable)

        self.__NonCondensablemodel = ComboModel(self.comboBoxNonCondensable, 1, 1)

        self.lineEditNonCondensable.configure('real', min=0.0)
        self.lineEditNonCondensable.bind(
            lambda: self.__boundary.getNonCondensableValue(
                self.__currentField, self.__currentNonCondensable),
            lambda v: self.__boundary.setNonCondensableValue(
                self.__currentField, self.__currentNonCondensable, v))


    def setup(self, case, fieldId):
        """
        Setup the widget
        """
        self.case = case
        self.notebook = NotebookModel(self.case)
        self.lineEditNonCondensable.setNotebookModel(self.notebook)
        self.__boundary = None
        self.__currentField = fieldId


    def showWidget(self, boundary):
        """
        Show the widget
        """
        self.__boundary = boundary

        NonCondensableList = NonCondensableModel(self.case).getNonCondensableByFieldId(self.__currentField)

        if len(NonCondensableList) > 0 :
            for nb in range(len(self.__NonCondensablemodel.getItems())):
                self.__NonCondensablemodel.delItem(0)

            for var in NonCondensableList :
                name = NonCondensableModel(self.case).getNonCondLabel(var)
                self.__NonCondensablemodel.addItem(self.tr(name), var)

            self.__currentNonCondensable = NonCondensableList[0]
            self.__NonCondensablemodel.setItem(str_model=self.__currentNonCondensable)
            self.lineEditNonCondensable.refresh()
            self.show()
        else :
            self.hideWidget()


    def hideWidget(self):
        """
        Hide the widget
        """
        self.hide()


    @Slot(int)
    def __slotChoiceNonCondensable(self, idx):
        """
        INPUT choice of non condensable
        """
        text = self.comboBoxNonCondensable.currentText()
        self.__currentNonCondensable = self.__NonCondensablemodel.dicoV2M[str(text)]

        self.lineEditNonCondensable.refresh()


#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------


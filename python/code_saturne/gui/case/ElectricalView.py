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
- ElectricalView
"""

#-------------------------------------------------------------------------------
# Standard modules
#-------------------------------------------------------------------------------

import os, logging

#-------------------------------------------------------------------------------
# Third-party modules
#-------------------------------------------------------------------------------

from code_saturne.gui.base.QtCore    import *
from code_saturne.gui.base.QtGui     import *
from code_saturne.gui.base.QtWidgets import *

#-------------------------------------------------------------------------------
# Application modules import
#-------------------------------------------------------------------------------

from code_saturne.model.Common import LABEL_LENGTH_MAX, GuiParam
from code_saturne.model.NotebookModel import NotebookModel
from code_saturne.gui.base.QtPage import ComboModel, RegExpValidator

from code_saturne.gui.case.ElectricalForm import Ui_ElectricalForm
from code_saturne.model.ElectricalModel import ElectricalModel

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("ElectricalView")
log.setLevel(GuiParam.DEBUG)

#-------------------------------------------------------------------------------
# Main class
#-------------------------------------------------------------------------------

class ElectricalView(QWidget, Ui_ElectricalForm):
    """
    """
    def __init__(self, parent, case, stbar):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_ElectricalForm.__init__(self)
        self.setupUi(self)

        # Units shown next to the values
        for field, unit in ((self.lineEditCurrent, 'A'),
                            (self.lineEditPower, 'W')):
            field.setUnit(unit)

        self.case = case
        self.notebook = NotebookModel(self.case)
        self.stbar = stbar
        self.case.undoStopGlobal()

        self.model = ElectricalModel(self.case)

        # Combo model
        self.modelJoule = ComboModel(self.comboBoxJouleModel, 4, 1)
        self.modelJoule.addItem(self.tr("AC/DC"), "AC/DC")
        self.modelJoule.addItem(self.tr("three-phase"), "three-phase")
        self.modelJoule.addItem(self.tr("AC/DC with Transformer coupling"), "AC/DC+Transformer")
        self.modelJoule.addItem(self.tr("three-phase with Transformer coupling"), "three-phase+Transformer")
        self.modelJoule.disableItem(str_model="AC/DC+Transformer")
        self.modelJoule.disableItem(str_model="three-phase+Transformer")

        self.modelScaling = ComboModel(self.comboBoxScalingModel, 3, 1)
        self.modelScaling.addItem(self.tr("general case"), "general_case")
        self.modelScaling.addItem(self.tr("plane define"), "plane_define")
        self.modelScaling.addItem(self.tr("user define"), "user")

        self.modelDirection = ComboModel(self.comboBoxDirection, 3, 1)
        self.modelDirection.addItem(self.tr("X"), "X")
        self.modelDirection.addItem(self.tr("Y"), "Y")
        self.modelDirection.addItem(self.tr("Z"), "Z")

        # Connections
        self.checkBoxScaling.clicked.connect(self.slotScaling)
        self.comboBoxJouleModel.activated[int].connect(self.slotJouleModel)
        self.comboBoxScalingModel.activated[int].connect(self.slotScalingModel)
        self.comboBoxDirection.activated[int].connect(self.slotDirection)

        self.lineEditPower.configure('real', min=0.0)
        self.lineEditPower.setNotebookModel(self.notebook)
        self.lineEditPower.bind(lambda: self.model.getPower(),
                                lambda v: self.model.setPower(v))
        self.lineEditCurrent.configure('real', min=0.0)
        self.lineEditCurrent.setNotebookModel(self.notebook)
        self.lineEditCurrent.bind(lambda: self.model.getCurrent(),
                                  lambda v: self.model.setCurrent(v))
        self.lineEditPlaneDefinitionA.configure('real')
        self.lineEditPlaneDefinitionA.setNotebookModel(self.notebook)
        self.lineEditPlaneDefinitionA.bind(
            lambda: self.model.getPlaneDefinition("A"),
            lambda v: self.model.setPlaneDefinition("A", v))
        self.lineEditPlaneDefinitionB.configure('real')
        self.lineEditPlaneDefinitionB.setNotebookModel(self.notebook)
        self.lineEditPlaneDefinitionB.bind(
            lambda: self.model.getPlaneDefinition("B"),
            lambda v: self.model.setPlaneDefinition("B", v))
        self.lineEditPlaneDefinitionC.configure('real')
        self.lineEditPlaneDefinitionC.setNotebookModel(self.notebook)
        self.lineEditPlaneDefinitionC.bind(
            lambda: self.model.getPlaneDefinition("C"),
            lambda v: self.model.setPlaneDefinition("C", v))
        self.lineEditPlaneDefinitionD.configure('real')
        self.lineEditPlaneDefinitionD.setNotebookModel(self.notebook)
        self.lineEditPlaneDefinitionD.bind(
            lambda: self.model.getPlaneDefinition("D"),
            lambda v: self.model.setPlaneDefinition("D", v))
        self.lineEditEpsilon.configure('real')
        self.lineEditEpsilon.setNotebookModel(self.notebook)
        self.lineEditEpsilon.bind(
            lambda: self.model.getPlaneDefinition("epsilon"),
            lambda v: self.model.setPlaneDefinition("epsilon", v))

        # Initialize widget
        self.__initializeWidget()

        self.case.undoStartGlobal()


    @Slot()
    def __initializeWidget(self):
        """
        Initialize widget
        """
        self.groupBoxRecalage.hide()

        if self.model.getScaling() == 'on':
            self.checkBoxScaling.setChecked(True)
            self.labelScalingModel.show()
            self.comboBoxScalingModel.show()
        else:
            self.checkBoxScaling.setChecked(False)
            self.labelScalingModel.hide()
            self.comboBoxScalingModel.hide()

        if self.model.getElectricalModel() == "joule":
            self.groupBoxJoule.show()
            self.groupBoxElectricArc.hide()

            model = self.model.getJouleModel()
            self.modelJoule.setItem(str_model=str(model))
            self.lineEditPower.refresh()

        elif self.model.getElectricalModel() == "arc":
            self.groupBoxJoule.hide()
            self.groupBoxElectricArc.show()

            self.lineEditCurrent.refresh()

            if self.model.getScaling() == 'on':
                model = self.model.getScalingModel()
                self.modelScaling.setItem(str_model=str(model))
                if model == 'plane_define':
                    self.groupBoxRecalage.show()
                    direction = self.model.getDirection()
                    self.modelDirection.setItem(str_model=str(direction))
                    self.lineEditPlaneDefinitionA.refresh()
                    self.lineEditPlaneDefinitionB.refresh()
                    self.lineEditPlaneDefinitionC.refresh()
                    self.lineEditPlaneDefinitionD.refresh()
                    self.lineEditEpsilon.refresh()


    @Slot(int)
    def slotJouleModel(self, idx):
        """
        Input Joule model.
        """
        text = self.comboBoxJouleModel.currentText()
        model = self.modelJoule.dicoV2M[str(text)]
        self.model.setJouleModel(model)


    @Slot()
    def slotScaling(self):
        """
        Input "Electric variables" scaling.
        """
        if self.checkBoxScaling.isChecked():
            self.model.setScaling("on")
        else:
            self.model.setScaling("off")

        self.__initializeWidget()


    @Slot(int)
    def slotScalingModel(self, idx):
        """
        Input scaling model.
        """
        text = self.comboBoxScalingModel.currentText()
        model = self.modelScaling.dicoV2M[text]
        self.model.setScalingModel(model)
        self.__initializeWidget()


    @Slot(int)
    def slotDirection(self, idx):
        """
        Input current density direction for scaling.
        """
        text = self.comboBoxDirection.currentText()
        direction = self.modelDirection.dicoV2M[str(text)]
        self.model.setDirection(direction)


#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

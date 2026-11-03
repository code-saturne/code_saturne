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
This module defines the 'Particles interactions' page.

This module contains the following classes:
- SolidView
"""

#-------------------------------------------------------------------------------
# Library modules import
#-------------------------------------------------------------------------------

import os, sys, string, types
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
from code_saturne.gui.base.QtPage import ComboModel
from code_saturne.gui.case.Solid import Ui_Solid
from code_saturne.model.SolidModel import SolidModel

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("SolidView")
log.setLevel(GuiParam.DEBUG)


#-------------------------------------------------------------------------------
# SolidView class
#-------------------------------------------------------------------------------

class SolidView(QWidget, Ui_Solid):
    """
    Particles interaction layout.
    """
    def __init__(self, parent, case):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_Solid.__init__(self)
        self.setupUi(self)

        self.case = case
        self.notebook = NotebookModel(self.case)
        self.case.undoStopGlobal()
        self.mdl = SolidModel(self.case)

        if self.mdl.mainFieldsModel.getSolidPhaseList() == []:
            self.groupBoxInteractions.hide()
            self.groupBoxGeneral.hide()
            self.labelNoParticles.show()
            return

        # Combo box models

        self.modelField = ComboModel(self.comboBoxField, 1, 1)
        for field in self.mdl.mainFieldsModel.getSolidPhaseList():
            label = field.label
            name = field.f_id
            self.modelField.addItem(self.tr(label), name)

        self.currentid = -1

        if len(self.mdl.mainFieldsModel.getSolidPhaseList()) > 0 :
            self.currentid = self.mdl.mainFieldsModel.getSolidPhaseList()[0].f_id
            self.modelField.setItem(str_model = self.currentid)

        self.modelFriction = ComboModel(self.comboBoxFriction, 3, 1)
        self.modelFriction.addItem(self.tr("none"), "none")
        self.modelFriction.addItem(self.tr("pressure"), "pressure")
        self.modelFriction.addItem(self.tr("fluxes"), "fluxes")

        self.modelGranular = ComboModel(self.comboBoxGranular, 3, 1)
        self.modelGranular.addItem(self.tr("none"), "none")
        self.modelGranular.addItem(self.tr("pressure"), "pressure")
        self.modelGranular.addItem(self.tr("fluxes"), "fluxes")

        self.modelKinetic = ComboModel(self.comboBoxKinetic, 3, 1)
        self.modelKinetic.addItem(self.tr("none"), "none")
        self.modelKinetic.addItem(self.tr("uncorrelated collision"), "uncorrelate_collision")
        self.modelKinetic.addItem(self.tr("correlated collision"), "correlate_collision")

        self.lineEditCompaction.configure('real', min=0.0, exclusive_min=True)
        self.lineEditCompaction.setNotebookModel(self.notebook)
        self.lineEditCompaction.bind(lambda: self.mdl.getCompaction(),
                                     lambda v: self.mdl.setCompaction(v))

        self.lineEditFrictonalThres.configure('real',
                                              min=0.0, exclusive_min=True)
        self.lineEditFrictonalThres.setNotebookModel(self.notebook)
        self.lineEditFrictonalThres.bind(
            lambda: self.mdl.getMinFrictionalThreshold(),
            lambda v: self.mdl.setMinFrictionalThreshold(v))

        self.lineEditElastCoef.configure('real', min=0.0)
        self.lineEditElastCoef.setNotebookModel(self.notebook)
        self.lineEditElastCoef.bind(
            lambda: self.mdl.getElastCoeff(self.currentid),
            lambda v: self.mdl.setElastCoeff(self.currentid, v))

        # Connect signals to slots
        self.comboBoxField.activated[int].connect(self.slotField)
        self.comboBoxFriction.activated[int].connect(self.slotFriction)
        self.comboBoxGranular.activated[int].connect(self.slotGranular)
        self.comboBoxKinetic.activated[int].connect(self.slotKinetic)
        self.checkBoxCoupling.clicked.connect(self.slotCoupling)

        # Show / hide polydispersed parameter
        has_qp_qfp = False
        for field in self.mdl.mainFieldsModel.getSolidPhaseList():
            if self.mdl.getTurbulenceModel(field.f_id) == "q2-q12":
                has_qp_qfp = True

        self.labelCoupling.setVisible(has_qp_qfp)
        self.checkBoxCoupling.setVisible(has_qp_qfp)
        if has_qp_qfp:
            isCoupling = self.mdl.getCouplingStatus() == "on"
            self.checkBoxCoupling.setChecked(isCoupling)


        # Initialize widget
        self.initializeVariables(self.currentid)

        self.case.undoStartGlobal()


    @Slot(int)
    def slotField(self, idx):
        """
        INPUT label for choice of field
        """
        text = self.comboBoxField.currentText()
        self.currentid = self.modelField.dicoV2M[text]
        self.initializeVariables(self.currentid)


    @Slot(int)
    def slotFriction(self, idx):
        """
        INPUT type for choice of friction model
        """
        text = self.comboBoxFriction.currentText()
        model = self.modelFriction.dicoV2M[text]
        self.mdl.setFrictionModel(self.currentid, model)


    @Slot(int)
    def slotGranular(self, idx):
        """
        INPUT type for choice of granular model
        """
        text = self.comboBoxGranular.currentText()
        model = self.modelGranular.dicoV2M[text]
        self.mdl.setGranularModel(self.currentid, model)


    @Slot(int)
    def slotKinetic(self, idx):
        """
        INPUT type for choice of kinetic model
        """
        text = self.comboBoxKinetic.currentText()
        model = self.modelKinetic.dicoV2M[text]
        self.mdl.setKineticModel(self.currentid, model)


    def initializeVariables(self, fieldId):
        """
        Initialize variables when a new fieldId is choosen
        """
        self.labelNoParticles.hide()

        self.lineEditCompaction.refresh()

        self.lineEditFrictonalThres.refresh()

        self.lineEditElastCoef.refresh()

        model = self.mdl.getFrictionModel(fieldId)
        self.modelFriction.setItem(str_model=model)

        model = self.mdl.getGranularModel(fieldId)
        self.modelGranular.setItem(str_model=model)

        model = self.mdl.getKineticModel(fieldId)
        self.modelKinetic.setItem(str_model = model)


    @Slot()
    def slotCoupling(self, checked):
        """
        check box for polydispersed coupling
        """
        status = 'off'
        if checked:
            status = 'on'
        self.mdl.setCouplingStatus(status)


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
This module defines the 'Interfacial area' page.

This module contains the following classes:
- InterfacialAreaView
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
from code_saturne.gui.case.InterfacialArea import Ui_InterfacialArea
from code_saturne.model.InterfacialAreaModel import InterfacialAreaModel
from code_saturne.model.MainFieldsModel import MainFieldsModel
from code_saturne.model.InterfacialForcesModel import InterfacialForcesModel
#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("InterfacialAreaView")
log.setLevel(GuiParam.DEBUG)


#-------------------------------------------------------------------------------
# SolidView class
#-------------------------------------------------------------------------------

class InterfacialAreaView(QWidget, Ui_InterfacialArea):
    """
    InterfacialAreaView layout.
    """
    def __init__(self, parent, case):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_InterfacialArea.__init__(self)
        self.setupUi(self)

        self.case = case
        self.notebook = NotebookModel(self.case)
        self.case.undoStopGlobal()
        self.mdl = InterfacialAreaModel(self.case)

        dispersed_fields = self.mdl.mainFieldsModel.getDispersedFieldList() + InterfacialForcesModel(self.case).getGLIMfields()

        if dispersed_fields == []:
            self.groupBoxField.hide()
            self.groupBoxMinMaxDiameter.hide()
            self.groupBoxModel.hide()
            self.labelNoDispersedPhase.show()
            self.mdl.remove()
            return

        # Combo box models
        id_to_set = -1
        self.modelField = ComboModel(self.comboBoxField, 1, 1)

        # For consistency with the previous pages, the second phase of the
        # Large Interface Model is set before the dispersed fields

        for field in dispersed_fields:
            label = field.label
            name = field.f_id
            self.modelField.addItem(self.tr(label), name)

        if len(dispersed_fields) > 0 and id_to_set == -1:
            id_to_set = dispersed_fields[0].f_id
            self.modelField.setItem(str_model=id_to_set)

        # case no field
        self.currentid = id_to_set

        self.modelModel = ComboModel(self.comboBoxModel, 2, 1)
        self.modelModel.addItem(self.tr("constant"), "constant")
        self.modelModel.addItem(self.tr("interfacial area transport"), "interfacial_area_transport")

        self.modelSourceTerm = ComboModel(self.comboBoxSourceTerm, 4, 1)

        self.modelSourceTerm.addItem(self.tr("No coalescence, no fragmentation"),"no_coalescence_no_fragmentation")
        self.modelSourceTerm.addItem(self.tr("Yao & Morel"),"wei_yao")
        self.modelSourceTerm.addItem(self.tr("Kamp & Colin"),"kamp_colin")
        self.modelSourceTerm.addItem(self.tr("Ruyer & Seiler"), "ruyer_seiler")
        self.modelSourceTerm.disableItem(2)  # Why ?

        self.lineEditDefaultDiameter.configure('real',
                                               min=0.0, exclusive_min=True)
        self.lineEditDefaultDiameter.setNotebookModel(self.notebook)
        self.lineEditDefaultDiameter.bind(
            lambda: self.mdl.getInitialDiameter(self.currentid),
            lambda v: self.mdl.setInitialDiameter(self.currentid, v))
        self.lineEditMinDiameter.configure('real', min=0.0, exclusive_min=True)
        self.lineEditMinDiameter.setNotebookModel(self.notebook)
        self.lineEditMinDiameter.bind(
            lambda: self.mdl.getMinDiameter(self.currentid),
            lambda v: self.mdl.setMinDiameter(self.currentid, v))
        self.lineEditMaxDiameter.configure('real', min=0.0, exclusive_min=True)
        self.lineEditMaxDiameter.setNotebookModel(self.notebook)
        self.lineEditMaxDiameter.bind(
            lambda: self.mdl.getMaxDiameter(self.currentid),
            lambda v: self.mdl.setMaxDiameter(self.currentid, v))

        # Connect signals to slots
        self.comboBoxField.activated[int].connect(self.slotField)
        self.comboBoxModel.activated[int].connect(self.slotModel)
        self.comboBoxSourceTerm.activated[int].connect(self.slotSourceTerm)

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
        field = self.mdl.mainFieldsModel.getFieldFromId(self.currentid)

        if field.phase == "gas" :
            self.modelSourceTerm.enableItem(0)
        else :
            self.modelSourceTerm.disableItem(0)


    @Slot(int)
    def slotModel(self, idx):
        """
        INPUT type for choice of model
        """
        text = self.comboBoxModel.currentText()
        model = self.modelModel.dicoV2M[text]
        self.mdl.setAreaModel(self.currentid, model)
        self.initializeVariables(self.currentid)


    @Slot(int)
    def slotSourceTerm(self, idx):
        """
        INPUT type for choice of model source term
        """
        text = self.comboBoxSourceTerm.currentText()
        model = self.modelSourceTerm.dicoV2M[text]
        self.mdl.setSourceTerm(self.currentid, model)


    def initializeVariables(self, fieldId):
        """
        Initialize variables when a new fieldId is choosen
        """
        self.labelNoDispersedPhase.hide()
        field = MainFieldsModel(self.case).getFieldFromId(fieldId)
        model = self.mdl.getAreaModel(fieldId)
        self.modelModel.setItem(str_model = model)

        self.lineEditDefaultDiameter.refresh()

        if self.mdl.getAreaModel(fieldId) == "constant" :
            self.groupBoxAreaTransport.hide()
            self.groupBoxMinMaxDiameter.hide()
        else :
            self.groupBoxAreaTransport.show()
            model = self.mdl.getSourceTerm(fieldId)
            self.modelSourceTerm.setItem(str_model = model)

            self.groupBoxMinMaxDiameter.show()

            self.lineEditMinDiameter.refresh()

            self.lineEditMaxDiameter.refresh()

            if field.phase != 'gas' :
                self.modelSourceTerm.disableItem(1)
                self.modelSourceTerm.disableItem(2)
                self.modelSourceTerm.disableItem(3)
            else:
                if MainFieldsModel(self.case).getPredefinedFlow() == "multiregime":
                    self.modelSourceTerm.disableItem(1)
                    self.modelSourceTerm.disableItem(2)
                    self.modelSourceTerm.enableItem(3)
                else:
                    self.modelSourceTerm.enableItem(1)
                    self.modelSourceTerm.enableItem(2)
                    self.modelSourceTerm.enableItem(3)

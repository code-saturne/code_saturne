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
This module defines the 'Nucleate boiling' page.

This module contains the following classes:
- NucleateBoilingView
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
from code_saturne.gui.case.NucleateBoiling import Ui_NucleateBoiling
from code_saturne.model.NucleateBoilingModel import NucleateBoilingModel
from code_saturne.model.InterfacialEnthalpyModel import InterfacialEnthalpyModel

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("NucleateBoilingView")
log.setLevel(GuiParam.DEBUG)


#-------------------------------------------------------------------------------
#  class InterfacialForces
#-------------------------------------------------------------------------------

class NucleateBoilingView(QWidget, Ui_NucleateBoiling):
    """
    Nucleate boiling model layout.
    """

    def __init__(self, parent):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_NucleateBoiling.__init__(self)
        self.setupUi(self)

    def setup(self, case):

        self.case = case
        self.notebook = NotebookModel(self.case)
        self.case.undoStopGlobal()
        self.mdl = NucleateBoilingModel(self.case)

        self.modelHeatTransferModel = ComboModel(self.comboBoxHeatTransferModel, 2, 1)
        self.modelHeatTransferModel.addItem(self.tr("Extended Kurul-Podowski model"), "extended_kurul-podowski")
        self.modelHeatTransferModel.addItem(self.tr("Standard Kurul-Podowski model"), "standard_kurul-podowski")

        self.modelWallFunctionModel = ComboModel(self.comboBoxWallFunctionModel, 3, 1)
        self.modelWallFunctionModel.addItem(self.tr("standard (single phase wall function)"), "standard")
        self.modelWallFunctionModel.addItem(self.tr("Koncar Tiselj-NED 2008"), "koncar")
        self.modelWallFunctionModel.addItem(self.tr("Mimouni et al-NED 2008"), "mimouni")
        if InterfacialEnthalpyModel(self.case).getPoolBoiling() == "on":
            self.modelWallFunctionModel.disableItem(str_model="koncar")
            self.modelWallFunctionModel.disableItem(str_model="mimouni")

        self.modelYPlus = ComboModel(self.comboBoxYPlus, 3, 1)
        self.modelYPlus.addItem(self.tr("Boundary cell center"), "center")
        self.modelYPlus.addItem(self.tr("Y+ = "), "Yplus_value")
        self.modelYPlus.addItem(self.tr("Nucleate bubble diameter"), "diameter")

        self.lineEditYPlus.configure('real', min=0.0, exclusive_min=True)
        self.lineEditYPlus.setNotebookModel(self.notebook)
        self.lineEditYPlus.bind(lambda: self.mdl.getYPlusValue(),
                                lambda v: self.mdl.setYPlusValue(v))
        self.lineEditMaxRadius.configure('real', min=0.0, exclusive_min=True)
        self.lineEditMaxRadius.setNotebookModel(self.notebook)
        self.lineEditMaxRadius.bind(lambda: self.mdl.getMaxRadius(),
                                    lambda v: self.mdl.setMaxRadius(v))
        self.lineEditMaxDiam.configure('real', min=0.0, exclusive_min=True)
        self.lineEditMaxDiam.setNotebookModel(self.notebook)
        self.lineEditMaxDiam.bind(lambda: self.mdl.getMaxDiameter(),
                                  lambda v: self.mdl.setMaxDiameter(v))
        self.lineEditMaxOverSaturation.configure('real',
                                                 min=0.0, exclusive_min=True)
        self.lineEditMaxOverSaturation.setNotebookModel(self.notebook)
        self.lineEditMaxOverSaturation.bind(
            lambda: self.mdl.getMaxOverSaturation(),
            lambda v: self.mdl.setMaxOverSaturation(v))
        self.lineEditThermalConductivity.configure('real',
                                                   min=0.0, exclusive_min=True)
        self.lineEditThermalConductivity.setNotebookModel(self.notebook)
        self.lineEditThermalConductivity.bind(
            lambda: self.mdl.getThermalConductivity(),
            lambda v: self.mdl.setThermalConductivity(v))
        self.lineEditDensity.configure('real', min=0.0, exclusive_min=True)
        self.lineEditDensity.setNotebookModel(self.notebook)
        self.lineEditDensity.bind(lambda: self.mdl.getDensity(),
                                  lambda v: self.mdl.setDensity(v))
        self.lineEditSpecificHeat.configure('real',
                                            min=0.0, exclusive_min=True)
        self.lineEditSpecificHeat.setNotebookModel(self.notebook)
        self.lineEditSpecificHeat.bind(lambda: self.mdl.getSpecificHeat(),
                                       lambda v: self.mdl.setSpecificHeat(v))
        self.lineEditThickness.configure('real', min=0.0, exclusive_min=True)
        self.lineEditThickness.setNotebookModel(self.notebook)
        self.lineEditThickness.bind(lambda: self.mdl.getThicknessValue(),
                                    lambda v: self.mdl.setThicknessValue(v))

        # Connect signals to slots
        self.comboBoxHeatTransferModel.activated[int].connect(self.slotHeatTransferModel)
        self.comboBoxWallFunctionModel.activated[int].connect(self.slotWallFunctionModel)
        self.comboBoxYPlus.activated[int].connect(self.slotYPlus)
        self.checkBoxThickness.clicked.connect(self.slotThickness)

        # load values
        isYPlus = self.mdl.getYPlusModel()
        self.modelYPlus.setItem(str_model=isYPlus)

        if isYPlus == "Yplus_value" :
           self.lineEditYPlus.show()
           self.lineEditYPlus.refresh()
        else :
           self.lineEditYPlus.hide()

        self.lineEditMaxRadius.refresh()
        self.lineEditMaxDiam.refresh()
        self.lineEditMaxOverSaturation.refresh()
        self.lineEditThermalConductivity.refresh()
        self.lineEditDensity.refresh()
        self.lineEditSpecificHeat.refresh()

        model = self.mdl.getHeatTransferModel()
        self.modelHeatTransferModel.setItem(str_model=model)
        if model == "standard_kurul-podowski" :
            self.labelMaxRadius.setEnabled(0)
            self.lineEditMaxRadius.setEnabled(0)
            self.labelMaxRadiusUnit.setEnabled(0)
            self.labelMaxDiam.setEnabled(0)
            self.lineEditMaxDiam.setEnabled(0)
            self.labelMaxDiamUnit.setEnabled(0)
        else :
            self.labelMaxRadius.setEnabled(1)
            self.lineEditMaxRadius.setEnabled(1)
            self.labelMaxRadiusUnit.setEnabled(1)
            self.labelMaxDiam.setEnabled(1)
            self.lineEditMaxDiam.setEnabled(1)
            self.labelMaxDiamUnit.setEnabled(1)

        isThickness = self.mdl.getThicknessStatus() == "on"
        self.checkBoxThickness.setChecked(isThickness)

        if isThickness :
            self.lineEditThickness.show()
            self.labelThickness1.show()
            self.labelThickness2.show()
            self.lineEditThickness.refresh()
        else :
            self.lineEditThickness.hide()
            self.labelThickness1.hide()
            self.labelThickness2.hide()

        model = self.mdl.getWallFunctionModel()
        self.modelWallFunctionModel.setItem(str_model=model)

        self.case.undoStartGlobal()

    @Slot(int)
    def slotHeatTransferModel(self, idx):
        """
        configure standard or extend kurul-podowski model
        """
        text = self.comboBoxHeatTransferModel.currentText()
        value = self.modelHeatTransferModel.dicoV2M[text]
        log.debug("slotHeatTransferModel -> %s" % value)
        self.mdl.setHeatTransferModel(value)
        if value == "standard_kurul-podowski" :
            self.labelMaxRadius.setEnabled(0)
            self.lineEditMaxRadius.setEnabled(0)
            self.labelMaxRadiusUnit.setEnabled(0)
            self.labelMaxDiam.setEnabled(0)
            self.lineEditMaxDiam.setEnabled(0)
            self.labelMaxDiamUnit.setEnabled(0)
        else :
            self.labelMaxRadius.setEnabled(1)
            self.lineEditMaxRadius.setEnabled(1)
            self.labelMaxRadiusUnit.setEnabled(1)
            self.labelMaxDiam.setEnabled(1)
            self.lineEditMaxDiam.setEnabled(1)
            self.labelMaxDiamUnit.setEnabled(1)
            self.lineEditMaxRadius.refresh()
            self.lineEditMaxDiam.refresh()


    @Slot(int)
    def slotWallFunctionModel(self, idx):
        """
        configure wall function model
        """
        text = self.comboBoxWallFunctionModel.currentText()
        value = self.modelWallFunctionModel.dicoV2M[text]
        log.debug("slotWallFunctionModel -> %s" % value)
        self.mdl.setWallFunctionModel(value)


    @Slot(int)
    def slotYPlus(self, idx):
        """
        configure Y Plus model
        """
        text = self.comboBoxYPlus.currentText()
        value = self.modelYPlus.dicoV2M[text]
        log.debug("slotYPlus -> %s" % value)
        self.mdl.setYPlusModel(value)

        if value == "Yplus_value" :
           self.lineEditYPlus.show()
           self.lineEditYPlus.refresh()
        else :
           self.lineEditYPlus.hide()


    @Slot(bool)
    def slotThickness(self, checked):
        """
        check box for Y Plus
        """
        status = 'off'
        if checked:
            status = 'on'
        self.mdl.setThicknessStatus(status)

        if status == 'on' :
            self.lineEditThickness.show()
            self.labelThickness1.show()
            self.labelThickness2.show()
            self.lineEditThickness.refresh()
        else :
            self.lineEditThickness.hide()
            self.labelThickness1.hide()
            self.labelThickness2.hide()

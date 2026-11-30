# -*- coding: utf-8 -*-

# -------------------------------------------------------------------------------

# This file is part of code_saturne, a general-purpose CFD tool.
#
# Copyright (C) 1998-2015 EDF S.A.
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

# -------------------------------------------------------------------------------

"""
This module defines the GroundwaterLaw model data management.

This module contains the following classes:
- GroundwaterLawView
"""

# -------------------------------------------------------------------------------
# Library modules import
# -------------------------------------------------------------------------------

import sys, logging
from functools import partial

# -------------------------------------------------------------------------------
# Third-party modules
# -------------------------------------------------------------------------------

from code_saturne.gui.base.QtCore import *
from code_saturne.gui.base.QtGui import *
from code_saturne.gui.base.QtWidgets import *

# -------------------------------------------------------------------------------
# Application modules import
# -------------------------------------------------------------------------------

from code_saturne.model.Common import GuiParam
from code_saturne.model.NotebookModel import NotebookModel
from code_saturne.gui.base.QtPage import ComboModel
from code_saturne.gui.case.GroundwaterLawForm import Ui_GroundwaterLawForm
from code_saturne.model.LocalizationModel import LocalizationModel, Zone
from code_saturne.gui.case.QMegEditorView import QMegEditorView
from code_saturne.model.GroundwaterLawModel import GroundwaterLawModel
from code_saturne.model.GroundwaterModel import GroundwaterModel
from code_saturne.model.DefineUserScalarsModel import DefineUserScalarsModel

# -------------------------------------------------------------------------------
# log config
# -------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("GroundwaterLawView")
log.setLevel(GuiParam.DEBUG)


# -------------------------------------------------------------------------------
# Main view class
# -------------------------------------------------------------------------------

class GroundwaterLawView(QWidget, Ui_GroundwaterLawForm):

    def __init__(self, parent=None):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_GroundwaterLawForm.__init__(self)
        self.setupUi(self)

        # Units shown next to the values
        for field, unit in ((self.lineEditLongitudinal, 'm'),
                            (self.lineEditTransverse, 'm'),
                            (self.lineEditDiffusivity, 'm²/s'),
                            (self.lineEditKd, 'm³/kg'),
                            (self.lineEditAlpha, 'm⁻¹'),
                            (self.lineEditKs, 'm/s'),
                            (self.lineEditKsXX, 'm/s'),
                            (self.lineEditKsYY, 'm/s'),
                            (self.lineEditKsZZ, 'm/s'),
                            (self.lineEditKsXY, 'm/s'),
                            (self.lineEditKsXZ, 'm/s'),
                            (self.lineEditKsYZ, 'm/s'),
                            (self.lineEditKsSaturated, 'm/s'),
                            (self.lineEditKsSaturatedXX, 'm/s'),
                            (self.lineEditKsSaturatedYY, 'm/s'),
                            (self.lineEditKsSaturatedZZ, 'm/s'),
                            (self.lineEditKsSaturatedXY, 'm/s'),
                            (self.lineEditKsSaturatedXZ, 'm/s'),
                            (self.lineEditKsSaturatedYZ, 'm/s'),
                            (self.lineEditSoilDensity, 'kg/m³')):
            field.setUnit(unit)
        self.case = None
        self.mdl = None
        self.scalar = ""
        self.list_scalars = []
        self.zone = None
        self.modelGroundwaterLawType = None
        self.modelNameDiff = None

    def setup(self, case, zone_name):
        self.case = case
        self.case.undoStopGlobal()

        for zone in LocalizationModel("VolumicZone", self.case).getZones():
            if zone.getLabel() == zone_name:
                self.zone = zone

        if self.zone.isNatureActivated("groundwater_law"):
            self.mdl = GroundwaterLawModel(self.case)

            # Combo model
            self.modelGroundwaterLawType = ComboModel(self.comboBoxType, 2, 1)
            self.modelGroundwaterLawType.addItem(self.tr("User law"), 'user')
            self.modelGroundwaterLawType.addItem(self.tr("Van Genuchten law"), 'VanGenuchten')
            self.modelNameDiff = ComboModel(self.comboBoxNameDiff, 1, 1)
            scalar_model = DefineUserScalarsModel(self.case)
            for s in scalar_model.getUserScalarNameList():
                self.list_scalars.append((s, self.tr("Additional scalar")))
            scalar_list = scalar_model.getUserScalarNameList()
            for s in scalar_model.getScalarsVarianceList():
                if s in scalar_list: scalar_list.remove(s)
            if scalar_list != []:
                self.scalar = scalar_list[0]
                for scalar in scalar_list:
                    self.modelNameDiff.addItem(scalar)
            self.initValueFields()
            self.setConnections()
            self.forgetStandardWindows()
            self.selectGroundwaterLawZones()
        else:  # TODO check if content of tab should remain visible or not
            self.displayDefaultView()
            self.setEnabled(False)
        self.case.undoStartGlobal()

    def displayDefaultView(self):
        self.forgetStandardWindows()
        self.groupBoxGroundProperties.show()
        self.groupBoxSoilDensity.show()
        self.groupBoxType.show()
        self.groupBoxVanGenuchten.show()
        self.groupBoxUser.hide()
        self.groupBoxSoluteProperties.hide()

    def setConnections(self):
        self.comboBoxType.activated[int].connect(self.slotGroundwaterLaw)
        self.pushButtonUserLaw.clicked.connect(self.slotFormula)
        self.comboBoxNameDiff.activated[int].connect(self.slotNameDiff)

    def initValueFields(self):
        """
        Set the model accessors of the value fields.
        """
        notebook = NotebookModel(self.case)

        fields = [(getattr(self, 'lineEdit' + w), partial(self.__getValue, k),
                   partial(self.__setValue, k))
                  for w, k in (('Ks', 'ks'), ('KsXX', 'ks_xx'),
                               ('KsYY', 'ks_yy'), ('KsZZ', 'ks_zz'),
                               ('KsXY', 'ks_xy'), ('KsXZ', 'ks_xz'),
                               ('KsYZ', 'ks_yz'), ('Thetas', 'thetas'),
                               ('Thetar', 'thetar'), ('N', 'n'), ('L', 'l'),
                               ('Alpha', 'alpha'), ('KsSaturated', 'ks'),
                               ('KsSaturatedXX', 'ks_xx'),
                               ('KsSaturatedYY', 'ks_yy'),
                               ('KsSaturatedZZ', 'ks_zz'),
                               ('KsSaturatedXY', 'ks_xy'),
                               ('KsSaturatedXZ', 'ks_xz'),
                               ('KsSaturatedYZ', 'ks_yz'),
                               ('ThetasSaturated', 'thetas'))]
        fields += [(getattr(self, 'lineEdit' + w),
                    partial(self.__getDispersionCoefficient, k),
                    partial(self.__setDispersionCoefficient, k))
                   for w, k in (('Longitudinal', 'longitudinal'),
                                ('Transverse', 'transverse'))]
        fields += [(self.lineEditSoilDensity,
                    self.__getSoilDensity, self.__setSoilDensity)]
        fields += [(getattr(self, 'lineEdit' + w),
                    partial(self.__getScalarProperty, k),
                    partial(self.__setScalarProperty, k))
                   for w, k in (('Diffusivity', 'diffusivity'),
                                ('Kd', 'kd'), ('_clstar', 'clstar'))]

        for field, getter, setter in fields:
            field.configure('real')
            field.setNotebookModel(notebook)
            field.bind(getter, setter)

    def __getValue(self, key):
        """
        Return a value of the groundwater law of the current zone.
        """
        return self.mdl.getValue(self.zone.getCodeNumber(), key)

    def __setValue(self, key, value):
        """
        Set a value of the groundwater law of the current zone.
        """
        self.mdl.setValue(self.zone.getCodeNumber(), key, value)

    def __getDispersionCoefficient(self, key):
        """
        Return a dispersion coefficient of the current zone.
        """
        return self.mdl.getDispersionCoefficient(self.zone.getCodeNumber(),
                                                 key)

    def __setDispersionCoefficient(self, key, value):
        """
        Set a dispersion coefficient of the current zone.
        """
        self.mdl.setDispersionCoefficient(self.zone.getCodeNumber(), key,
                                          value)

    def __getSoilDensity(self):
        """
        Return the soil density of the current zone.
        """
        return self.mdl.getSoilDensity(self.zone.getCodeNumber())

    def __setSoilDensity(self, value):
        """
        Set the soil density of the current zone.
        """
        self.mdl.setSoilDensity(self.zone.getCodeNumber(), value)

    def __getScalarProperty(self, key):
        """
        Return a property of the selected scalar in the current zone.
        """
        return self.mdl.getGroundWaterScalarPropertyByZone(
            self.scalar, self.zone.getCodeNumber(), key)

    def __setScalarProperty(self, key, value):
        """
        Set a property of the selected scalar in the current zone.
        """
        self.mdl.setGroundWaterScalarPropertyByZone(
            self.scalar, self.zone.getCodeNumber(), key, value)

    @Slot()
    def selectGroundwaterLawZones(self):
        label = self.zone.getLabel()
        name = self.zone.getCodeNumber()

        if hasattr(self, "modelScalars"): del self.modelScalars
        log.debug("slotSelectGroundwaterLawZones label %s " % label)

        self.groupBoxGroundProperties.show()

        # ground properties
        self.groupBoxSoilDensity.show()
        self.lineEditSoilDensity.refresh()

        if GroundwaterModel(self.case).getGroundwaterModel() not in ("off", "saturated"):
            self.groupBoxType.show()

            choice = self.mdl.getGroundwaterLawModel(name)
            self.modelGroundwaterLawType.setItem(str_model=choice)

            if choice == "user":
                self.groupBoxVanGenuchten.hide()
                self.groupBoxUser.show()
                exp = self.mdl.getGroundwaterLawFormula(name)
                if exp:
                    self.pushButtonUserLaw.setFormula(exp)
                else:
                    self.pushButtonUserLaw.setFormulaRequired()
            else:
                self.groupBoxVanGenuchten.show()
                self.groupBoxUser.hide()
                self.initializeVanGenuchten(name)
        else:
            self.groupBoxSaturated.show()
            if GroundwaterModel(self.case).getPermeabilityType() == "anisotropic":
                self.labelKsSaturated.hide()
                self.lineEditKsSaturated.hide()
                self.lineEditKsSaturatedXX.refresh()
                self.lineEditKsSaturatedYY.refresh()
                self.lineEditKsSaturatedZZ.refresh()
                self.lineEditKsSaturatedXY.refresh()
                self.lineEditKsSaturatedXZ.refresh()
                self.lineEditKsSaturatedYZ.refresh()
            else:
                self.labelKsSaturatedXX.hide()
                self.labelKsSaturatedYY.hide()
                self.labelKsSaturatedZZ.hide()
                self.labelKsSaturatedXY.hide()
                self.labelKsSaturatedXZ.hide()
                self.labelKsSaturatedYZ.hide()
                self.lineEditKsSaturatedXX.hide()
                self.lineEditKsSaturatedYY.hide()
                self.lineEditKsSaturatedZZ.hide()
                self.lineEditKsSaturatedXY.hide()
                self.lineEditKsSaturatedXZ.hide()
                self.lineEditKsSaturatedYZ.hide()
                self.lineEditKsSaturated.refresh()
            self.lineEditThetasSaturated.refresh()

        # solute properties
        scal = self.scalar
        if scal == "":
            self.groupBoxSoluteProperties.hide()
        else:
            self.groupBoxSoluteProperties.show()

            self.modelNameDiff.setItem(str_model=str(scal))
            self.lineEditDiffusivity.refresh()
            self.lineEditKd.refresh()
            # chemistry model
            if GroundwaterModel(self.case).getChemistryModel(scal) == "kd_precipitation":
                self.lineEdit_clstar.show()
                self.label_clstar.show()
                self.lineEdit_clstar.refresh()
            else:
                self.lineEdit_clstar.hide()
                self.label_clstar.hide()

        self.lineEditLongitudinal.refresh()
        self.lineEditTransverse.refresh()

    def initializeVanGenuchten(self, name):
        """
        initialize variables for groupBoxVanGenuchten
        """
        self.lineEditThetas.refresh()
        self.lineEditThetar.refresh()
        self.lineEditN.refresh()
        self.lineEditL.refresh()
        self.lineEditAlpha.refresh()
        if GroundwaterModel(self.case).getPermeabilityType() == "anisotropic":
            self.labelKs.hide()
            self.lineEditKs.hide()
            self.lineEditKsXX.refresh()
            self.lineEditKsYY.refresh()
            self.lineEditKsZZ.refresh()
            self.lineEditKsXY.refresh()
            self.lineEditKsXZ.refresh()
            self.lineEditKsYZ.refresh()
        else:
            self.labelKsXX.hide()
            self.labelKsYY.hide()
            self.labelKsZZ.hide()
            self.labelKsXY.hide()
            self.labelKsXZ.hide()
            self.labelKsYZ.hide()
            self.lineEditKsXX.hide()
            self.lineEditKsYY.hide()
            self.lineEditKsZZ.hide()
            self.lineEditKsXY.hide()
            self.lineEditKsXZ.hide()
            self.lineEditKsYZ.hide()
            self.lineEditKs.refresh()

    def forgetStandardWindows(self):
        """
        For forget standard windows
        """
        self.groupBoxGroundProperties.hide()
        self.groupBoxType.hide()
        self.groupBoxUser.hide()
        self.groupBoxVanGenuchten.hide()
        self.groupBoxSaturated.hide()
        self.groupBoxSoluteProperties.hide()

    @Slot(int)
    def slotGroundwaterLaw(self, idx):
        """
        Method to call 'getState' with correct arguements for 'rho'
        """
        name = self.zone.getCodeNumber()
        text = self.comboBoxType.currentText()
        choice = self.modelGroundwaterLawType.dicoV2M[str(text)]

        self.mdl.setGroundwaterLawModel(name, choice)

        if choice == "user":
            self.groupBoxVanGenuchten.hide()
            self.groupBoxUser.show()
            exp = self.mdl.getGroundwaterLawFormula(name)
            if exp:
                self.pushButtonUserLaw.setFormula(exp)
            else:
                self.pushButtonUserLaw.setFormulaRequired()
        else:
            self.groupBoxVanGenuchten.show()
            self.groupBoxUser.hide()
            self.initializeVanGenuchten(name)


    @Slot()
    def slotFormula(self):
        """
        User formula for Groundwater functions
        """
        label = self.zone.getLabel()
        name = self.zone.getCodeNumber()

        exp, req, sym = self.mdl.getGroundwaterLawFormulaComponents(name)

        exa = """#example: \n""" + self.mdl.getDefaultGroundwaterLawFormula()

        dialog = QMegEditorView(parent=self,
                                function_type='vol',
                                zone_name=label,
                                variable_name='capacity+saturation+permeability',
                                expression=exp,
                                required=req,
                                symbols=sym,
                                examples=exa)

        if dialog.exec():
            result = dialog.get_result()
            log.debug("slotFormula -> %s" % str(result))
            self.mdl.setGroundwaterLawFormula(name, str(result))
            self.pushButtonUserLaw.setFormula(result)

    @Slot(int)
    def slotNameDiff(self, idx):
        """
        Method to choose the scalar which properties shall be changed
        """
        text = self.comboBoxNameDiff.currentText()
        log.debug("slotNameDiff -> %s" % (text))
        self.scalar = str(text)
        scalar = self.scalar
        self.lineEditDiffusivity.refresh()
        self.lineEditKd.refresh()
        if GroundwaterModel(self.case).getChemistryModel(scalar) == "EK":
            self.lineEdit_clstar.show()
            self.label_clstar.show()
            self.lineEdit_clstar.refresh()
        else:
            self.lineEdit_clstar.hide()
            self.label_clstar.hide()


# -------------------------------------------------------------------------------
# Testing part
# -------------------------------------------------------------------------------


if __name__ == "__main__":
    pass

# -------------------------------------------------------------------------------
# End
# -------------------------------------------------------------------------------

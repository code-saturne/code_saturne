# -*- coding: utf-8 -*-

# -------------------------------------------------------------------------------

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

# -------------------------------------------------------------------------------

"""
This module contains the following classes:
- ValueDelegate
- StandardItemModelBoundaries
- LagrangianBoundariesView
"""

# -------------------------------------------------------------------------------
# Standard modules
# -------------------------------------------------------------------------------
import logging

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

from code_saturne.gui.case.LagrangianBoundaryForm import Ui_LagrangianBoundaryForm
from code_saturne.model.LagrangianBoundariesModel import LagrangianBoundariesModel
from code_saturne.model.LagrangianModel import LagrangianModel
from code_saturne.model.LagrangianStatisticsModel import LagrangianStatisticsModel
from code_saturne.model.CoalCombustionModel import CoalCombustionModel

# -------------------------------------------------------------------------------
# log config
# -------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("LagrangianBoundaryView")
log.setLevel(GuiParam.DEBUG)


# -------------------------------------------------------------------------------
# Main class
# -------------------------------------------------------------------------------

class LagrangianBoundaryView(QWidget, Ui_LagrangianBoundaryForm):
    """
    """

    def __init__(self, parent):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_LagrangianBoundaryForm.__init__(self)
        self.setupUi(self)

    def setup(self, case):

        self.case = case
        self.notebook = NotebookModel(self.case)
        self.case.undoStopGlobal()
        self.model = LagrangianBoundariesModel(self.case)
        self.zone = None
        self.dicoM2V = {}
        self.dicoV2M = {}

        self._setConnections()
        self._setValidators()

        self.case.undoStartGlobal()

    def _setValidators(self):
        self.lineEditIJNBP.configure('integer', min=0)
        self.lineEditIJNBP.setNotebookModel(self.notebook)
        self.lineEditIJNBP.bind(
            lambda: self.model.getNumberOfParticulesInSetValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setNumberOfParticulesInSetValue(
                self.zone.getLabel(), self.iset, v))
        self.lineEditIJFRE.configure('integer', min=0)
        self.lineEditIJFRE.setNotebookModel(self.notebook)
        self.lineEditIJFRE.bind(
            lambda: self.model.getInjectionFrequencyValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setInjectionFrequencyValue(
                self.zone.getLabel(), self.iset, v))
        self.lineEditICLST.configure('integer', min=0)
        self.lineEditICLST.setNotebookModel(self.notebook)
        self.lineEditICLST.bind(
            lambda: self.model.getParticleGroupNumberValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setParticleGroupNumberValue(
                self.zone.getLabel(), self.iset, v))
        self.lineEditIDEBT.configure('real', min=0.0)
        self.lineEditIDEBT.setNotebookModel(self.notebook)
        self.lineEditIDEBT.bind(
            lambda: self.model.getMassFlowRateValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setMassFlowRateValue(
                self.zone.getLabel(), self.iset, v))
        self.lineEditIPOIT.configure('real', min=0.0, exclusive_min=True)
        self.lineEditIPOIT.setNotebookModel(self.notebook)
        self.lineEditIPOIT.bind(
            lambda: self.model.getStatisticalWeightValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setStatisticalWeightValue(
                self.zone.getLabel(), self.iset, v))
        self.lineEditIROPT.configure('real', min=0.0, exclusive_min=True)
        self.lineEditIROPT.setNotebookModel(self.notebook)
        self.lineEditIROPT.bind(
            lambda: self.model.getDensityValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setDensityValue(
                self.zone.getLabel(), self.iset, v))
        self.lineEditIRCOLM.configure('real', min=0.0)
        self.lineEditIRCOLM.setNotebookModel(self.notebook)
        self.lineEditIRCOLM.bind(
            lambda: self.model.getFoulingIndexValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setFoulingIndexValue(
                self.zone.getLabel(), self.iset, v))
        self.lineEditIUNO.configure('real')
        self.lineEditIUNO.setNotebookModel(self.notebook)
        self.lineEditIUNO.bind(
            lambda: self.model.getVelocityNormValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setVelocityNormValue(
                self.zone.getLabel(), self.iset, v))
        self.lineEditIUPT.configure('real')
        self.lineEditIUPT.setNotebookModel(self.notebook)
        self.lineEditIUPT.bind(
            lambda: self.model.getVelocityDirectionValue(
                self.zone.getLabel(), self.iset, "x"),
            lambda v: self.model.setVelocityDirectionValue(
                self.zone.getLabel(), self.iset, "x", v))
        self.lineEditIVPT.configure('real')
        self.lineEditIVPT.setNotebookModel(self.notebook)
        self.lineEditIVPT.bind(
            lambda: self.model.getVelocityDirectionValue(
                self.zone.getLabel(), self.iset, "y"),
            lambda v: self.model.setVelocityDirectionValue(
                self.zone.getLabel(), self.iset, "y", v))
        self.lineEditIWPT.configure('real')
        self.lineEditIWPT.setNotebookModel(self.notebook)
        self.lineEditIWPT.bind(
            lambda: self.model.getVelocityDirectionValue(
                self.zone.getLabel(), self.iset, "z"),
            lambda v: self.model.setVelocityDirectionValue(
                self.zone.getLabel(), self.iset, "z", v))
        self.lineEditITPT.configure('real')
        self.lineEditITPT.setNotebookModel(self.notebook)
        self.lineEditITPT.bind(
            lambda: self.model.getTemperatureValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setTemperatureValue(
                self.zone.getLabel(), self.iset, v))
        self.lineEditICPT.configure('real')
        self.lineEditICPT.setNotebookModel(self.notebook)
        self.lineEditICPT.bind(
            lambda: self.model.getSpecificHeatValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setSpecificHeatValue(
                self.zone.getLabel(), self.iset, v))
        self.lineEditIEPSI.configure('real')
        self.lineEditIEPSI.setNotebookModel(self.notebook)
        self.lineEditIEPSI.bind(
            lambda: self.model.getEmissivityValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setEmissivityValue(
                self.zone.getLabel(), self.iset, v))
        self.lineEditIDPT.configure('real', min=0.0)
        self.lineEditIDPT.setNotebookModel(self.notebook)
        self.lineEditIDPT.bind(
            lambda: self.model.getDiameterValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setDiameterValue(
                self.zone.getLabel(), self.iset, v))
        self.lineEditIVDPT.configure('real')
        self.lineEditIVDPT.setNotebookModel(self.notebook)
        self.lineEditIVDPT.bind(
            lambda: self.model.getDiameterVarianceValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setDiameterVarianceValue(
                self.zone.getLabel(), self.iset, v))
        self.lineEditINUCHL.configure('integer', min=0)
        self.lineEditINUCHL.setNotebookModel(self.notebook)
        self.lineEditINUCHL.bind(
            lambda: self.model.getCoalNumberValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setCoalNumberValue(
                self.zone.getLabel(), self.iset, v))
        self.lineEditIHPT.configure('real')
        self.lineEditIHPT.setNotebookModel(self.notebook)
        self.lineEditIHPT.bind(
            lambda: self.model.getCoalTemperatureValue(
                self.zone.getLabel(), self.iset),
            lambda v: self.model.setCoalTemperatureValue(
                self.zone.getLabel(), self.iset, v))

    def _setConnections(self):
        self.comboBoxBoundary.activated[int].connect(self.slotSetParticleBoundary)
        self.lineEditNbSets.editingFinished.connect(self.slotNbSets)
        self.spinBoxICLAS.valueChanged.connect(self.slotICLAS)
        self.comboBoxIPOIT.activated[int].connect(self.slotIPOITChoice)
        self.comboBoxIJUVW.activated[int].connect(self.slotIJUVW)
        self.comboBoxIJRTP.activated[int].connect(self.slotIJRTP)

    def showWidget(self, zone):
        self.zone = zone
        self.show()
        self._hideSubWidgets()
        self._defineV2MDictionary()
        self._fillComboBoxes()
        self._loadCase()

    def _hideSubWidgets(self):
        self.groupBoxNbSets.hide()
        self.groupBoxSetNumber.hide()
        self.groupBoxMain.hide()
        self.groupBoxRate.hide()
        self.groupBoxVelocity.hide()
        self.groupBoxTemperature.hide()
        self.groupBoxDiameter.hide()
        self.groupBoxCoal.hide()

    def _defineV2MDictionary(self):
        if self.model.getFoulingStatus() == "on":
            self.dicoM2V = {
                "wall": {"inlet": self.tr("Particles inlet"),
                         "bounce": self.tr("Particles rebound"),
                         "deposit1": self.tr("Deposition and elimination"),
                         "deposit2": self.tr("Deposition"),
                         "fouling": self.tr("Fouling")},
                "inlet": {"inlet": self.tr("Particles inlet"),
                          "bounce": self.tr("Particles rebound"),
                          "outlet": self.tr("Particles outlet")},
                "outlet": {"outlet": self.tr("Particles outlet")},
                "free_inlet_outlet": {"inlet": self.tr("Particles inlet"),
                                      "outlet": self.tr("Particles outlet")},
                "imposed_p_outlet": {"outlet": self.tr("Particles outlet")},
                "symmetry": {"part_symmetry": self.tr("Particles symmetry"),
                             "bounce": self.tr("Particles rebound")}
            }[self.zone.getNature()]
        else:
            self.dicoM2V = {
                "wall": {"inlet": self.tr("Particles inlet"),
                         "bounce": self.tr("Particles rebound"),
                         "deposit1": self.tr("Deposition and elimination"),
                         "deposit2": self.tr("Deposition")},
                "inlet": {"inlet": self.tr("Particles inlet"),
                          "bounce": self.tr("Particles rebound"),
                          "outlet": self.tr("Particles outlet")},
                "outlet": {"outlet": self.tr("Particles outlet")},
                "free_inlet_outlet": {"inlet": self.tr("Particles inlet"),
                                      "outlet": self.tr("Particles outlet")},
                "imposed_p_outlet": {"outlet": self.tr("Particles outlet")},
                "symmetry": {"part_symmetry": self.tr("Particles symmetry"),
                             "bounce": self.tr("Particles rebound")}
            }[self.zone.getNature()]
        self.dicoV2M = {}
        for k, v in self.dicoM2V.items():
            self.dicoV2M[v] = k

    def _fillComboBoxes(self):
        self.modelParticleBoundary = ComboModel(self.comboBoxBoundary, 1, 1)
        for key, value in self.dicoM2V.items():
            self.modelParticleBoundary.addItem(value, key)
        self.modelIPOIT = ComboModel(self.comboBoxIPOIT, 2, 1)
        self.modelIPOIT.addItem(self.tr("Mass flow rate"), "rate")
        self.modelIPOIT.addItem(self.tr("Statistical weight set by values"), "prescribed")
        self.modelIJUVW = ComboModel(self.comboBoxIJUVW, 3, 1)
        self.modelIJUVW.addItem(self.tr("Fluid velocity"), "fluid")
        self.modelIJUVW.addItem(self.tr("Normal direction velocity"), "norm")
        self.modelIJUVW.addItem(self.tr("Velocity given by values"), "components")
        self.modelIJRTP = ComboModel(self.comboBoxIJRTP, 2, 1)
        self.modelIJRTP.addItem(self.tr("Fluid temperature"), "fluid")
        self.modelIJRTP.addItem(self.tr("Temperature set by values"), "prescribed")

    def _loadCase(self):
        nature = self.zone.getNature()
        label = self.zone.getLabel()
        self.model.setCurrentBoundaryNode(nature, label)
        interaction = self.model.getBoundaryChoice(nature, label)
        if interaction not in self.dicoM2V.keys():
            print("error: BC '" + label + "' (" + nature + ") type '"
                  + interaction + "' requested\n"
                                  "       but model is not active: set to rebound")
            interaction = 'bounce'
            self.model.setBoundaryChoice(nature, label, interaction)
        self.modelParticleBoundary.setItem(str_model=interaction)
        self.slotSetParticleBoundary(
            self.dicoM2V[interaction])  # this is needed because setItem does not trigger comboBox activation
        if interaction == "inlet":
            nb_sets = self.model.getNumberOfSetsValue()
            self.updateInletDisplay(nb_sets)

    def hideWidget(self):
        self.hide()

    def updateInletDisplay(self, nb_sets):
        self.lineEditNbSets.setText(str(nb_sets))
        if int(nb_sets) > 0:
            self.groupBoxSetNumber.show()
            self.spinBoxICLAS.setMinimum(1)
            self.spinBoxICLAS.setMaximum(nb_sets)
            self.spinBoxICLAS.setValue(1)
            self.slotICLAS(1)
        else:
            self.groupBoxSetNumber.hide()
            self.groupBoxMain.hide()
            self.groupBoxRate.hide()
            self.groupBoxVelocity.hide()
            self.groupBoxTemperature.hide()
            self.groupBoxDiameter.hide()
            self.groupBoxCoal.hide()

    @Slot()
    def slotNbSets(self):
        nb_sets = str(self.lineEditNbSets.text())
        try:
            nb_sets = int(nb_sets)
        except Exception:
            nb_sets = self.model.getNumberOfSetsValue()
            self.lineEditNbSets.setText(str(nb_sets))
            return
        self.model.setNumberOfSetsValue(nb_sets)
        self.updateInletDisplay(nb_sets)

        return

    @Slot(int)
    def slotSetParticleBoundary(self, idx):
        text = self.comboBoxBoundary.currentText()
        interaction = self.dicoV2M[text]
        self.model.setBoundaryChoice(self.zone.getNature(), self.zone.getLabel(), interaction)
        if interaction == "inlet":
            self.groupBoxNbSets.show()
        else:
            self.lineEditNbSets.setText("0")
            self.groupBoxNbSets.hide()

    @Slot(int)
    def slotICLAS(self, iset):
        """
        Input ICLAS.
        """
        self.iset = iset
        label = self.zone.getLabel()
        interaction = self.dicoV2M[str(self.comboBoxBoundary.currentText())]
        if interaction == "inlet":
            self.model.setCurrentSetNode(iset)

        # Main variables
        self.groupBoxMain.show()
        self.lineEditIJNBP.refresh()
        self.lineEditIJFRE.refresh()

        lagStatisticsModel = LagrangianStatisticsModel(self.case)
        if lagStatisticsModel.getGroupOfParticlesValue() > 0:
            self.lineEditICLST.refresh()
            self.labelICLST.show()
            self.lineEditICLST.show()
        else:
            self.labelICLST.hide()
            self.lineEditICLST.hide()

        # Rate / stat. weight
        self.groupBoxRate.show()
        choice = self.model.getStatisticalWeightChoice(label, self.iset)
        self.modelIPOIT.setItem(str_model=choice)
        text = self.modelIPOIT.dicoM2V[choice]
        self.slotIPOITChoice(text)

        # Velocity
        self.groupBoxVelocity.show()
        choice = self.model.getVelocityChoice(label, self.iset)
        self.modelIJUVW.setItem(str_model=choice)
        text = self.modelIJUVW.dicoM2V[choice]
        self.slotIJUVW(text)

        # Fouling
        self.lineEditIRCOLM.refresh()

        # Temperature
        lagModel = LagrangianModel(self.case)
        part_model = lagModel.getParticlesModel()
        status = lagModel.getHeating()
        if part_model == "thermal" and status == "on":
            self.groupBoxTemperature.show()
            choice = self.model.getTemperatureChoice(label, self.iset)
            self.modelIJRTP.setItem(str_model=choice)
            text = self.modelIJRTP.dicoM2V[choice]
            self.slotIJRTP(text)

            self.lineEditICPT.refresh()
            self.lineEditIEPSI.refresh()

        # Coals
        if CoalCombustionModel(self.case).getCoalCombustionModel("only") != 'off':
            self.groupBoxCoal.show()
            self.lineEditINUCHL.refresh()
            self.lineEditIHPT.refresh()

        # Diameter
        self.groupBoxDiameter.show()

        self.lineEditIDPT.refresh()
        self.lineEditIVDPT.refresh()

        # Coal
        if CoalCombustionModel(self.case).getCoalCombustionModel("only") != 'off':
            self.labelIROPT.hide()
            self.labelUnitIROPT.hide()
            self.lineEditIROPT.hide()
        else:
            self.labelIROPT.show()
            self.labelUnitIROPT.show()
            self.lineEditIROPT.show()
            self.lineEditIROPT.refresh()


    @Slot(int)
    def slotIPOITChoice(self, idx):
        """
        Input IPOIT.
        """
        text = self.comboBoxIPOIT.currentText()
        choice = self.modelIPOIT.dicoV2M[str(text)]
        self.model.setStatisticalWeightChoice(self.zone.getLabel(), self.iset, choice)
        self.frameMassRate.hide()
        self.frameStatisticalWeight.hide()
        if choice == "rate":
            self.frameMassRate.show()
            self.lineEditIDEBT.refresh()
            self.model.setStatisticalWeightValue(self.zone.getLabel(), self.iset, 1)
        elif choice == "prescribed":
            self.frameStatisticalWeight.show()
            self.lineEditIPOIT.refresh()


    @Slot(int)
    def slotIJUVW(self, idx):
        """
        Input IJUVW.
        """
        text = self.comboBoxIJUVW.currentText()
        choice = self.modelIJUVW.dicoV2M[str(text)]
        self.model.setVelocityChoice(self.zone.getLabel(), self.iset, choice)
        self.frameVelocityNorm.hide()
        self.frameVelocityValues.hide()
        if choice == "norm":
            self.frameVelocityNorm.show()
            self.lineEditIUNO.refresh()
        elif choice == "components":
            self.frameVelocityValues.show()
            self.lineEditIUPT.refresh()
            self.lineEditIVPT.refresh()
            self.lineEditIWPT.refresh()


    @Slot(int)
    def slotIJRTP(self, idx):
        """
        Input IJRTP.
        """
        text = self.comboBoxIJRTP.currentText()
        choice = self.modelIJRTP.dicoV2M[str(text)]
        self.model.setTemperatureChoice(self.zone.getLabel(), self.iset, choice)
        if choice == "prescribed":
            self.frameTemperature.show()
            self.lineEditITPT.refresh()
        else:
            self.frameTemperature.hide()


# -------------------------------------------------------------------------------
# End
# -------------------------------------------------------------------------------

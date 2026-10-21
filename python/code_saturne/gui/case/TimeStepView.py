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
- TimeStepView
"""

#-------------------------------------------------------------------------------
# Library modules import
#-------------------------------------------------------------------------------

import logging
from functools import partial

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
from code_saturne.gui.base.QtPage import ComboModel
from code_saturne.gui.case.TimeStepForm import Ui_TimeStepForm
from code_saturne.model.TimeStepModel import TimeStepModel
from code_saturne.model.HTSModel import HTSModel
from code_saturne.model.NotebookModel import NotebookModel

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("TimeStepView")
log.setLevel(GuiParam.DEBUG)

#-------------------------------------------------------------------------------
# Main class
#-------------------------------------------------------------------------------

class TimeStepView(QWidget, Ui_TimeStepForm):
    """
    """
    def __init__(self, parent, case, tree):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_TimeStepForm.__init__(self)
        self.setupUi(self)

        self.case = case
        self.case.undoStopGlobal()
        self.mdl = TimeStepModel(self.case)
        self.browser = tree

        self.hts_activated = HTSModel(self.case).getHTSModel() != 'off'

        # Check if xml contains deprecated steady algorithm
        has_deprecated_steady = False
        if str(self.mdl.getTimePassing()) == '-1':
            has_deprecated_steady = True

       # Combo model
        if has_deprecated_steady:
            self.modelTimeOptions = ComboModel(self.comboBoxOptions,4,1)
        else:
            self.modelTimeOptions = ComboModel(self.comboBoxOptions,3,1)
        self.modelTimeOptions.addItem(self.tr("Constant"), '0')
        self.modelTimeOptions.addItem(self.tr("Time varying (adaptive)"), '1')
        self.modelTimeOptions.addItem(self.tr("Steady (local time step)"), '2')
        if has_deprecated_steady:
            self.modelTimeOptions.addItem(self.tr("Deprecated: steady (constant relaxation coefficient)"), '-1')

        self.comboBoxNTERUP.setVisible(not self.hts_activated)
        self.labelNTERUP.setVisible(not self.hts_activated)
        self.spinBoxNTERUP.setVisible(not self.hts_activated)

        self.modelNTERUP = ComboModel(self.comboBoxNTERUP,3,1)
        self.modelNTERUP.addItem(self.tr("SIMPLE"), 'simple')
        self.modelNTERUP.addItem(self.tr("SIMPLEC"), 'simplec')
        self.modelNTERUP.addItem(self.tr("Inner iterations"), 'piso')
        self.comboBoxNTERUP.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)

        self.modelTimeStop = ComboModel(self.comboBoxStopCrit, 2, 1)
        self.modelTimeStop.addItem(self.tr("Number of time steps"), "iterations")
        self.modelTimeStop.addItem(self.tr("Physical time (s)"), "maximum_time")
        self.modelTimeStop.addItem(self.tr("Additional time steps"), "iterations_add")
        self.modelTimeStop.addItem(self.tr("Additional physical time (s)"), "maximum_time_add")

        # Connections
        self.comboBoxOptions.activated[int].connect(self.slotTimePassing)
        self.checkBoxIPTLRO.clicked.connect(self.slotThermalTimeStep)
        self.comboBoxNTERUP.activated[int].connect(self.slotNTERUP)
        self.spinBoxNTERUP.valueChanged.connect(self.slotNTERUP2)
        self.comboBoxStopCrit.activated[int].connect(self.slotStopCritModel)

        # Value fields: type, bounds and model accessors.
        # Values may also be given as notebook variables.

        self.notebook = NotebookModel(self.case)

        self.lineEditDTREF.configure('real', min=0.0, exclusive_min=True)
        self.__bindField(self.lineEditDTREF, 'time_step_ref',
                         self.mdl.getTimeStep, self.mdl.setTimeStep)

        self.lineEditRELXST.configure('real', min=0.0, max=1.0,
                                      exclusive_min=True)
        self.__bindField(self.lineEditRELXST, 'relaxation_coefficient',
                         self.mdl.getRelaxCoefficient,
                         self.mdl.setRelaxCoefficient)

        self.lineEditCOUMAX.configure('real', min=0.0, exclusive_min=True)
        self.__bindOption(self.lineEditCOUMAX, 'max_courant_num')

        self.lineEditFOUMAX.configure('real', min=0.0, exclusive_min=True)
        self.__bindOption(self.lineEditFOUMAX, 'max_fourier_num')

        self.lineEditCDTMIN.configure('real', min=0.0, max=1.0,
                                      exclusive_min=True)
        self.__bindOption(self.lineEditCDTMIN, 'time_step_min_factor')

        self.lineEditCDTMAX.configure('real', min=1.0)
        self.__bindOption(self.lineEditCDTMAX, 'time_step_max_factor')

        self.lineEditVARRDT.configure('real', min=0.0, exclusive_min=True)
        self.__bindOption(self.lineEditVARRDT, 'time_step_var')

        # The stop criterion value is an integer or a real, depending on
        # the criterion; its type is set in __setStopCritDisplay.
        self.lineEditStop.configure('integer', min=0)
        self.lineEditStop.setNotebookModel(self.notebook)
        self.lineEditStop.bind(self.__getStopValue,
                               self.__setStopValue,
                               self.__getStopReference,
                               self.__setStopReference)

        # Initialization

        idtvar = self.mdl.getTimePassing()
        idtvar_p = idtvar

        # Constraints on time step from Turbulence model

        from code_saturne.model.TurbulenceModel import TurbulenceModel
        model = TurbulenceModel(self.case).getTurbulenceModel()
        del TurbulenceModel

        if model in ('LES_Smagorinsky', 'LES_dynamique', 'LES_WALE'):
            idtvar = 0

            # Deactivate all modes except constant time step
            for itm in self.modelTimeOptions.getItems():
                if str(itm) != "0":
                    self.modelTimeOptions.disableItem(str_model=itm)

        # Constraints on time step from Lagrangian model

        from code_saturne.model.LagrangianModel import LagrangianModel
        model = LagrangianModel(self.case).getLagrangianModel()
        if model in ['one_way', 'two_way']:
            if idtvar not in [0, 1]:
                idtvar = 0

            # Deactivate certain modes
            for itm in self.modelTimeOptions.getItems():
                if str(itm) == "2":
                    self.modelTimeOptions.disableItem(str_model=itm)
                elif str(itm) == "1" and model == 'two_way':
                    self.modelTimeOptions.disableItem(str_model=itm)

        # Constraints on time step from compressible model

        from code_saturne.model.CompressibleModel import CompressibleModel
        model = CompressibleModel(self.case).getCompressibleModel()
        if model != 'off':
            if idtvar not in [0, 1]:
                idtvar = 0

            # Deactivate steady time step
            # Using list to allow additions in the future
            for itm in self.modelTimeOptions.getItems():
                if str(itm) in ["2"]:
                    self.modelTimeOptions.disableItem(str_model=itm)

            self.labelNTERUP.setText("Velocity-Pressure algorithm\nsub-iterations on Navier-Stokes")
            self.comboBoxNTERUP.hide()
            self.spinBoxNTERUP.show()

        # Constraints on time step from groundwater model

        from code_saturne.model.GroundwaterModel import GroundwaterModel
        model = GroundwaterModel(self.case).getGroundwaterModel()
        if model != 'off':
            if idtvar not in [0, 1]:
                idtvar = 0

            # Deactivate all modes except constant time step
            for itm in self.modelTimeOptions.getItems():
                if str(itm) != "0":
                    self.modelTimeOptions.disableItem(str_model=itm)

        # Change time step option if required by model constraints

        if idtvar_p != idtvar:
            self.mdl.setTimePassing(idtvar)

        if self.mdl.thermalCase():
            if self.mdl.getThermalTimeStep() == 'on':
                self.checkBoxIPTLRO.setChecked(True)
            else:
                self.checkBoxIPTLRO.setChecked(False)
        else:
            self.labelIPTLRO.hide()
            self.checkBoxIPTLRO.hide()
            self.mdl.RemoveThermalTimeStepNode()

        self.__setTimePassingDisplay(idtvar)
        self.__setStopCritDisplay()

        self.case.undoStartGlobal()


    def __setTimePassingDisplay(self, idtvar):
        """
        Choices based on IDTVAR.
        """

        self.modelTimeOptions.setItem(str_model=str(idtvar))

        if idtvar in (-1, 2):
            if idtvar == -1:
                self.modelNTERUP.enableItem(str_model = 'simple')
                self.modelNTERUP.disableItem(str_model = 'simplec')
            elif idtvar == 2:
                self.modelNTERUP.disableItem(str_model = 'simple')
                self.modelNTERUP.enableItem(str_model = 'simplec')
            self.modelNTERUP.disableItem(str_model = 'piso')

            m_prev, c_prev = self.mdl.getStopCriterion()
            for m in ('maximum_time', 'maximum_time_add'):
                if m_prev == m:
                    dtref = self.mdl.getTimeStep()
                    value = int(float(c_prev) / float(dtref))
                    model = 'iterations'
                    if m[-4:] == '_add':
                        model += '_add'
                    self.mdl.setStopCriterion(model, value)
                    self.__setStopCritDisplay()

                self.modelTimeStop.disableItem(str_model=m)

        else:
            self.modelNTERUP.disableItem(str_model = 'simple')
            self.modelNTERUP.enableItem(str_model = 'simplec')
            self.modelNTERUP.enableItem(str_model = 'piso')

            self.modelTimeStop.enableItem(str_model='maximum_time')
            self.modelTimeStop.enableItem(str_model='maximum_time_add')

        algo = self.mdl.getVelocityPressureAlgorithm()
        self.modelNTERUP.setItem(str_model=algo)
        if algo == 'piso':
            self.spinBoxNTERUP.show()
        else:
            self.spinBoxNTERUP.hide()

        value = self.mdl.getVelocityPressureParamSweepNumber()
        if value is not None:
            self.spinBoxNTERUP.setValue(value)

        if idtvar == -1:
            self.labelRELXST.setVisible(not self.hts_activated)
            self.lineEditRELXST.setVisible(not self.hts_activated)
            self.labelDTREF.hide()
            self.labelDTREFunit.hide()
            self.lineEditDTREF.hide()
            if not self.hts_activated:
                self.lineEditRELXST.refresh()

        else:
            self.labelRELXST.hide()
            self.lineEditRELXST.hide()
            self.labelDTREF.show()
            self.labelDTREFunit.show()
            self.lineEditDTREF.show()
            self.lineEditDTREF.refresh()

        if idtvar in (1, 2):
            if not self.hts_activated:
                self.lineEditCOUMAX.refresh()
                self.lineEditCDTMIN.refresh()
                self.lineEditCDTMAX.refresh()
                self.lineEditVARRDT.refresh()

            self.lineEditFOUMAX.refresh()

            _hide_dt_params = self.hts_activated and idtvar == 2
            self.groupBoxTimeStep.setVisible(not _hide_dt_params)
            self.groupBoxStopCriterion.setVisible(not _hide_dt_params)

            # If HT solver and steady state, only steady state
            self.lineEditDTREF.setVisible(not(self.hts_activated and idtvar == 2))
            self.labelDTREF.setVisible(not(self.hts_activated and idtvar == 2))
            self.labelDTREFunit.setVisible(not(self.hts_activated and idtvar == 2))

            self.labelFOUMAX.setVisible((not self.hts_activated) or idtvar == 1)
            self.lineEditFOUMAX.setVisible((not self.hts_activated) or idtvar == 1)

            self.labelCOUMAX.setVisible(not self.hts_activated)
            self.lineEditCOUMAX.setVisible(not self.hts_activated)


            self.labelCDTMIN.setVisible(not self.hts_activated)
            self.lineEditCDTMIN.setVisible(not self.hts_activated)
            self.labelCDTMAX.setVisible(not self.hts_activated)
            self.lineEditCDTMAX.setVisible(not self.hts_activated)
            self.labelVARRDT.setVisible(not self.hts_activated)
            self.lineEditVARRDT.setVisible(not self.hts_activated)

        else:
            self.labelCOUMAX.hide()
            self.lineEditCOUMAX.hide()
            self.labelFOUMAX.hide()
            self.lineEditFOUMAX.hide()
            self.labelCDTMIN.hide()
            self.lineEditCDTMIN.hide()
            self.labelCDTMAX.hide()
            self.lineEditCDTMAX.hide()
            self.labelVARRDT.hide()
            self.lineEditVARRDT.hide()


    def __setStopCritDisplay(self):
        """
        Stop criterion option
        """

        model, value = self.mdl.getStopCriterion()

        if model in ("iterations", "iterations_add"):
            self.lineEditStop.setValueType('integer')
        elif model in ("maximum_time", "maximum_time_add"):
            self.lineEditStop.setValueType('real')

        self.modelTimeStop.setItem(str_model=str(model))
        self.lineEditStop.refresh()


    def __bindField(self, field, tag, getter, setter):
        """
        Connect a value field to model accessors, the value being
        stored under 'tag' in node "time_parameters".
        """
        field.setNotebookModel(self.notebook)
        field.bind(getter, setter,
                   partial(self.mdl.getNotebookReference, tag),
                   partial(self.mdl.setNotebookReference, tag))


    def __bindOption(self, field, tag):
        """
        Connect a value field to a time step option.
        """
        self.__bindField(field, tag,
                         partial(self.mdl.getOptions, tag),
                         partial(self.mdl.setOptions, tag))


    def __getStopValue(self):
        """
        Return the stop criterion value.
        """
        return self.mdl.getStopCriterion()[1]


    def __setStopValue(self, value):
        """
        Set the value of the current stop criterion.
        """
        model = self.mdl.getStopCriterion()[0]
        self.mdl.setStopCriterion(model, value)


    def __getStopReference(self):
        """
        Return the notebook variable defining the stop criterion value.
        """
        model = self.mdl.getStopCriterion()[0]
        return self.mdl.getNotebookReference(model)


    def __setStopReference(self, name):
        """
        Set the notebook variable defining the stop criterion value.
        """
        model = self.mdl.getStopCriterion()[0]
        self.mdl.setNotebookReference(model, name)


    @Slot(int)
    def slotTimePassing(self, idx):
        """
        Input IDTVAR.
        """
        text = self.comboBoxOptions.currentText()
        idtvar = int(self.modelTimeOptions.dicoV2M[str(self.comboBoxOptions.currentText())])

        self.mdl.setTimePassing(idtvar)

        self.__setTimePassingDisplay(idtvar)


    @Slot(int)
    def slotStopCritModel(self, idx):
        """
        Select stop criterion model
        """
        text = self.comboBoxStopCrit.currentText()
        m_prev, c_prev = self.mdl.getStopCriterion()
        model = self.modelTimeStop.dicoV2M[str(text)]

        value = c_prev
        if m_prev in ("iterations", "iterations_add"):
            if model in ("maximum_time", "maximum_time_add"):
                dtref = self.mdl.getTimeStep()
                value = float(c_prev) * float(dtref)
        elif m_prev in ("maximum_time", "maximum_time_add"):
            if model in ("iterations", "iterations_add"):
                dtref = self.mdl.getTimeStep()
                value = int(float(c_prev) / float(dtref))

        self.mdl.setStopCriterion(model, value)

        self.__setStopCritDisplay()


    @Slot(int)
    def slotNTERUP(self,idx):
        """
        Set value for parameterNTERUP
        """
        text = self.comboBoxNTERUP.currentText()
        NTERUP = self.modelNTERUP.dicoV2M[text]
        self.mdl.setVelocityPressureAlgorithm(NTERUP)
        if NTERUP == 'piso':
            self.spinBoxNTERUP.show()
            value = self.mdl.getVelocityPressureParamSweepNumber()
            self.spinBoxNTERUP.setValue(value)
        else:
            self.spinBoxNTERUP.hide()
        self.browser.configureTree(self.case)
        log.debug("slotNTERUP-> %s" % NTERUP)


    @Slot(int)
    def slotNTERUP2(self, var):
        """
        Set value for velocity-pressure parameter sweep number
        """
        self.mdl.setVelocityPressureParamSweepNumber(var)
        log.debug("slotNTERUP2-> %s" % var)


    @Slot(bool)
    def slotThermalTimeStep(self):
        """
        Input IPTLRO.
        """
        if self.checkBoxIPTLRO.isChecked():
            self.mdl.setThermalTimeStep("on")
        else:
            self.mdl.setThermalTimeStep("off")


#-------------------------------------------------------------------------------
# Testing part
#-------------------------------------------------------------------------------

if __name__ == "__main__":
    pass

#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

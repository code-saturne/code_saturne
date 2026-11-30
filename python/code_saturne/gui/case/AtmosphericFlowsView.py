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
- AtmosphericFlowsView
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

from code_saturne.model.Common import GuiParam
from code_saturne.model.NotebookModel import NotebookModel
from code_saturne.gui.base.QtPage import from_qvariant
from code_saturne.model.AtmosphericFlowsModel  import AtmosphericFlowsModel
from code_saturne.gui.case.AtmosphericFlowsForm   import Ui_AtmosphericFlowsForm

if QT_API == "PYQT6":
    from code_saturne.gui.case import resources_pages_rc

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("AtmosphericFlowsView")
log.setLevel(GuiParam.DEBUG)

#-------------------------------------------------------------------------------
# Main class
#-------------------------------------------------------------------------------

class AtmosphericFlowsView(QWidget, Ui_AtmosphericFlowsForm):
    """
    Main class
    """
    def __init__(self, parent, case):
        """
        Constructor
        """
        # Setup base classes
        QWidget.__init__(self, parent)
        Ui_AtmosphericFlowsForm.__init__(self)
        self.setupUi(self)

        # Units shown next to the values
        for field, unit in ((self.lineEditLongCenter, '°'),
                            (self.lineEditLatCenter, '°')):
            field.setUnit(unit)

        # create model
        model = AtmosphericFlowsModel(case)
        self.__model = model
        self.case = case

        self.notebook = NotebookModel(self.case)
        self.case.undoStopGlobal()

        # Define connection
        self.radioButtonMeteoData.clicked.connect(self.__slotButtonMeteoData)
        self.pushButtonMeteoData.pressed.connect(self.__slotSearchMeteoData)

        self.radioButtonLargeScaleMeteo.clicked.connect(self.__slotButtonLargeScaleMeteo)
        self.groupBoxActChemistry.clicked[bool].connect(
            self.__slotGroupBoxActChemistry)
        self.comboBoxChemistryModel.currentIndexChanged[int].connect(
            self.__slotComboBoxChemistryModel)

        # The definitions selected while initializing only change the
        # displayed quantities: values are not stored before the end
        # of the initialization.
        self.__initializing = True
        self.comboBoxUstarOrdLMO.currentIndexChanged[int].connect(self.__slotComboBoxUstarOrDlmo)
        self.comboBoxUrefOrdLMO.currentIndexChanged[int].connect(self.__slotComboBoxUrefOrDlmo)

        self.spinBoxDomainOrientation.valueChanged[int].connect(self.slotDomainOrientation)
        self.dateTimeEdit.dateTimeChanged[QDateTime].connect(self.__slotDateTime)
        self.spinBoxWindDir.valueChanged[int].connect(self.slotWindDir)

        # Initialize the widgets in groupBoxMeteoData
        isMeteoDataChecked = model.getMeteoDataStatus() == 'on'
        self.radioButtonMeteoData.setChecked(isMeteoDataChecked)
        #self.groupBoxMeteoData.setChecked(isMeteoDataChecked)
        self.labelMeteoFile.setText(str(self.__model.getMeteoDataFileName()))

        # Validate lineEdits in groupBoxLargeScaleMeteo
        self.lineEditLongCenter.configure('real')
        self.lineEditLongCenter.setNotebookModel(self.notebook)
        self.lineEditLongCenter.bind(lambda: self.__model.getLongitude(),
                                     lambda v: self.__model.setLongitude(v))
        self.lineEditLatCenter.configure('real')
        self.lineEditLatCenter.setNotebookModel(self.notebook)
        self.lineEditLatCenter.bind(lambda: self.__model.getLatitude(),
                                    lambda v: self.__model.setLatitude(v))

        self.lineEditLargeScaleRoughness.configure('real')
        self.lineEditLargeScaleRoughness.setNotebookModel(self.notebook)
        self.lineEditLargeScaleRoughness.bind(
            lambda: self.__model.getMeteoZ0(),
            lambda v: self.__model.setMeteoZ0(v))
        self.lineEditPressureSeaLevel.configure('real')
        self.lineEditPressureSeaLevel.setNotebookModel(self.notebook)
        self.lineEditPressureSeaLevel.bind(
            lambda: self.__model.getMeteoPsea(),
            lambda v: self.__model.setMeteoPsea(v))
        self.lineEditTemperatureSeaLevel.configure('real')
        self.lineEditTemperatureSeaLevel.setNotebookModel(self.notebook)
        self.lineEditTemperatureSeaLevel.bind(
            lambda: self.__model.getMeteoT0(),
            lambda v: self.__model.setMeteoT0(v))

        self.lineEditZref.configure('real')
        self.lineEditZref.setNotebookModel(self.notebook)
        self.lineEditZref.bind(lambda: self.__model.getMeteoZref(),
                               lambda v: self.__model.setMeteoZref(v))

        self.lineEditHumiditySeaLevel.configure('real')
        self.lineEditHumiditySeaLevel.setNotebookModel(self.notebook)
        self.lineEditHumiditySeaLevel.bind(
            lambda: self.__model.getMeteoQw0(),
            lambda v: self.__model.setMeteoQw0(v))
        self.lineEditUstarOrDlmo.configure('real')
        self.lineEditUstarOrDlmo.setNotebookModel(self.notebook)
        self.lineEditUstarOrDlmo.bind(self.__getUstarOrDlmo,
                                      self.__setUstarOrDlmo)
        self.lineEditUrefOrDlmo.configure('real')
        self.lineEditUrefOrDlmo.setNotebookModel(self.notebook)
        self.lineEditUrefOrDlmo.bind(self.__getUrefOrDlmo,
                                     self.__setUrefOrDlmo)
        self.lineEditHumidityFriction.configure('real')
        self.lineEditHumidityFriction.setNotebookModel(self.notebook)
        self.lineEditHumidityFriction.bind(
            lambda: self.__model.getMeteoQwstar(),
            lambda v: self.__model.setMeteoQwstar(v))

        # Initialize the widgets in groupBoxLargeScaleMeteo
        isLargeScaleMeteoChecked = model.getLargeScaleMeteoStatus() == 'on'
        self.radioButtonLargeScaleMeteo.setChecked(isLargeScaleMeteoChecked)
        #self.groupBoxLargeScaleMeteo.setChecked(isLargeScaleMeteoChecked)

        self.lineEditLongCenter.refresh()
        self.lineEditLatCenter.refresh()

        self.lineEditLargeScaleRoughness.refresh()

        self.lineEditPressureSeaLevel.refresh()

        self.lineEditTemperatureSeaLevel.refresh()

        self.lineEditZref.refresh()

        tmpVar = model.getMeteoUstar()
        if tmpVar >= 0:
            self.comboBoxUstarOrdLMO.setCurrentIndex(0)
        else:
            # Get value before overwritting it
            tmpVar = model.getMeteoDlmo()
            self.comboBoxUstarOrdLMO.setCurrentIndex(1)

        self.lineEditUstarOrDlmo.refresh()

        tmpVar = model.getMeteoUref()
        if tmpVar >= 0:
            self.comboBoxUrefOrdLMO.setCurrentIndex(0)
        else:
            # Get value before overwritting it
            tmpVar = model.getMeteoDlmo()
            self.comboBoxUrefOrdLMO.setCurrentIndex(1)

        self.lineEditUrefOrDlmo.refresh()

        self.__initializing = False

        tmpVar=model.getDomainOrientation()
        self.spinBoxDomainOrientation.setValue(int(tmpVar))

        tmpVar=model.getWindDir()
        self.spinBoxWindDir.setValue(int(tmpVar))

        self.lineEditHumiditySeaLevel.refresh()

        self.lineEditHumidityFriction.refresh()


        startTimeStr = model.getStartTime()
        startTime = QDateTime.fromString(startTimeStr, "yyyy-MM-dd HH:mm:ss")
        self.dateTimeEdit.setDateTime(startTime)

        # Initialize the widgets in groupBoxActChemistry
        isChemistryChecked = model.getChemistryStatus() == 'on'
        self.groupBoxActChemistry.setChecked(isChemistryChecked)
        self.comboBoxChemistryModel.setEnabled(isChemistryChecked)
        self.labelChemistryModel.setEnabled(isChemistryChecked)

        self.comboBoxChemistryModel.addItem(
            self.tr("Simplified (NOx-O3)"), "simplified")
        self.comboBoxChemistryModel.addItem(
            self.tr("CB05 (20 species)"), "cb05")
        self.comboBoxChemistryModel.addItem(
            self.tr("RACMS (52 species)"), "racms")
        self.comboBoxChemistryModel.addItem(
            self.tr("User-defined (SPACK)"), "spack")

        chemModel = model.getChemistryModel()
        idx = self.comboBoxChemistryModel.findData(chemModel)
        if idx >= 0:
            self.comboBoxChemistryModel.setCurrentIndex(idx)

        if isMeteoDataChecked == isLargeScaleMeteoChecked:
            if isMeteoDataChecked == True:
                isLargeScaleMeteoChecked = False
                self.__model.setLargeScaleMeteoStatus('off')
            else:
                isMeteoDataChecked = True
                self.__model.setMeteoDataStatus('on')

        self.__updateMeteoDataType()

        self.case.undoStartGlobal()


    #--------------- Functions for the groupBox LargeScalaMeteData--------------
    @Slot(QDateTime)
    def __slotDateTime(self, startTime):
            if hasattr(startTime, 'toPython'):  # Pyside6
                self.__model.setStartTime(startTime.toPython())
            else: # PyQt5
                self.__model.setStartTime(startTime.toPyDateTime())

    @Slot(int)
    def __slotComboBoxUrefOrDlmo(self, indCurrent):
        if indCurrent==0:
            self.labelDimRefVel.setText("m/s")
            self.comboBoxUrefOrdLMO.model().item(1).setEnabled(True)
            self.labelReferenceHeight.setEnabled(True)
            self.lineEditZref.setEnabled(True)
            self.labelDimZref.setEnabled(True)
        elif indCurrent==1:
            self.labelDimRefVel.setText("m<sup>-1</sup>")
            self.comboBoxUrefOrdLMO.SelectedIndex = 0;
            self.comboBoxUrefOrdLMO.model().item(1).setEnabled(False)
            self.__model.setMeteoUref(-1.)
            self.labelReferenceHeight.setEnabled(False)
            self.lineEditZref.setEnabled(False)
            self.labelDimZref.setEnabled(False)

        # Store the current value (or notebook variable) for the selected
        # definition.
        if not self.__initializing:
            self.lineEditUrefOrDlmo.apply()

    def __getUstarOrDlmo(self):
        """
        Return the friction velocity or the inverse Monin-Obukhov length,
        depending on the selected definition.
        """
        if self.comboBoxUstarOrdLMO.currentIndex() == 1:
            return self.__model.getMeteoDlmo()
        return self.__model.getMeteoUstar()

    def __setUstarOrDlmo(self, val):
        """
        Set the friction velocity or the inverse Monin-Obukhov length,
        depending on the selected definition.
        """
        if self.comboBoxUstarOrdLMO.currentIndex() == 0:
            self.__model.setMeteoUstar(val)
        elif self.comboBoxUstarOrdLMO.currentIndex() == 1:
            self.__model.setMeteoDlmo(val)
            self.__model.setMeteoUstar(-1.)

    def __getUrefOrDlmo(self):
        """
        Return the reference velocity or the inverse Monin-Obukhov length,
        depending on the selected definition.
        """
        if self.comboBoxUrefOrdLMO.currentIndex() == 1:
            return self.__model.getMeteoDlmo()
        return self.__model.getMeteoUref()

    def __setUrefOrDlmo(self, val):
        """
        Set the reference velocity or the inverse Monin-Obukhov length,
        depending on the selected definition.
        """
        if self.comboBoxUrefOrdLMO.currentIndex() == 0:
            self.__model.setMeteoUref(val)
        elif self.comboBoxUrefOrdLMO.currentIndex() == 1:
            self.__model.setMeteoDlmo(val)
            self.__model.setMeteoUref(-1.)

    @Slot(int)
    def __slotComboBoxUstarOrDlmo(self, indCurrent):
        if indCurrent==0:
            self.labelDimZRef.setText("m/s")
            self.comboBoxUstarOrdLMO.model().item(1).setEnabled(True)
        elif indCurrent==1:
            self.labelDimZRef.setText("m<sup>-1</sup>")
            self.comboBoxUstarOrdLMO.SelectedIndex = 0;
            self.comboBoxUstarOrdLMO.model().item(1).setEnabled(False)
            self.__model.setMeteoUstar(-1.)

        # Store the current value (or notebook variable) for the selected
        # definition.
        if not self.__initializing:
            self.lineEditUstarOrDlmo.apply()


    @Slot(int)
    def slotDomainOrientation(self, text):
        val = self.spinBoxDomainOrientation.value()
        self.__model.setDomainOrientation(val)


    @Slot(int)
    def slotWindDir(self, idx):
        val = self.spinBoxWindDir.value()
        self.__model.setWindDir(val)


    @Slot(bool)
    def __slotGroupBoxActChemistry(self, checked):
        """
        Called when groupBox state changed
        """
        status = 'off'
        if checked:
            status = 'on'

        self.groupBoxActChemistry.setChecked(checked)
        self.__model.setChemistryStatus(status)
        self.comboBoxChemistryModel.setEnabled(checked)
        self.labelChemistryModel.setEnabled(checked)


    @Slot(int)
    def __slotComboBoxChemistryModel(self, index):
        """
        Called when chemistry model choice changes.
        """
        chemModel = self.comboBoxChemistryModel.itemData(index)
        self.__model.setChemistryModel(chemModel)

    #--------------- Functions for the groupBox  MeteoDataFile-----------------

    def __updateMeteoDataType(self):
        """
        Called when radioButton clicked
        """
        if self.__model.getMeteoDataStatus() == 'on':
            self.radioButtonMeteoData.setChecked(True)
            self.groupBoxMeteoData.show()
        else:
            self.radioButtonMeteoData.setChecked(False)
            self.groupBoxMeteoData.hide()

        if self.__model.getLargeScaleMeteoStatus() == 'on':
            self.radioButtonLargeScaleMeteo.setChecked(True)
            self.groupBoxLargeScaleMeteo.show()
        else:
            self.radioButtonLargeScaleMeteo.setChecked(False)
            self.groupBoxLargeScaleMeteo.hide()


    @Slot()
    def __slotButtonMeteoData(self):
        """
        Called when radioButton clicked
        """
        if self.radioButtonMeteoData.isChecked():
            if self.__model.getMeteoDataStatus() == 'on':
                return # No change
            self.__model.setMeteoDataStatus('on')
            self.__model.setLargeScaleMeteoStatus('off')
            self.__updateMeteoDataType()


    @Slot()
    def __slotButtonLargeScaleMeteo(self):
        """
        Called when groupBox state changed
        """
        if self.radioButtonLargeScaleMeteo.isChecked():
            if self.__model.getLargeScaleMeteoStatus() == 'on':
                return # No change
            self.__model.setMeteoDataStatus('off')
            self.__model.setLargeScaleMeteoStatus('on')
            self.__updateMeteoDataType()


    @Slot()
    def __slotSearchMeteoData(self):
        """
        Select a meteorological file of data
        """
        data = self.case['data_path']
        title = self.tr("Meteorological file of data.")
        filetypes = self.tr("Meteo data (*meteo*);;All Files (*)")
        file = QFileDialog.getOpenFileName(self, title, data, filetypes)[0]
        file = str(file)
        if not file:
            return
        file = os.path.basename(file)
        if not data:
            data = os.getcwd()
        if file not in os.listdir(data):
            title = self.tr("Warning")
            msg   = self.tr("This selected file is not in the DATA directory")
            QMessageBox.information(self, title, msg)
        else:
            self.labelMeteoFile.setText(str(file))
            self.__model.setMeteoDataFileName(file)

#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

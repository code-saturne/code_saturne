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
- StandardItemModelVolumicNames
- StandardItemModelBoundariesNames
- LagrangianStatisticsView
"""

#-------------------------------------------------------------------------------
# Standard modules
#-------------------------------------------------------------------------------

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
from code_saturne.gui.case.LagrangianStatisticsForm import Ui_LagrangianStatisticsForm
from code_saturne.model.LagrangianStatisticsModel import LagrangianStatisticsModel
from code_saturne.model.LagrangianModel import LagrangianModel


#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("LagrangianStatisticsView")
log.setLevel(GuiParam.DEBUG)


#-------------------------------------------------------------------------------
# StandarItemModel for volumic variables names
#-------------------------------------------------------------------------------

class StandardItemModelVolumicNames(QStandardItemModel):
    def __init__(self, model):
        """
        """
        QStandardItemModel.__init__(self)

        self.headers = [self.tr("Variable Name (Mean value)"),
                        self.tr("Variable Name (Variance)"),
                        self.tr("Active")]
        self.setColumnCount(len(self.headers))
        self.model = model
        self.initData()


    def initData(self):

        self.dataVolumicNames = []
        vnames = self.model.getVariablesNamesVolume()
        for vname in vnames:
            if vname[0:5] == "mean_":
                labelv = "var_" + vname[5:]
                compute = self.model.getComputeVolStatusFromName(vname)
                line = [vname, labelv, compute]
            elif vname[0:4] == "var_":
                compute = self.model.getComputeVolStatusFromName(vname)
                continue # group with mean
            else:
                labelv = ""
                compute = self.model.getComputeVolStatusFromName(vname)
                line = [vname, labelv, compute]

            row = self.rowCount()
            self.setRowCount(row+1)
            self.dataVolumicNames.append(line)


    def data(self, index, role):

        if not index.isValid():
            return

        # ToolTips
        if role == Qt.ItemDataRole.ToolTipRole:
            if index.column() in [0, 1]:
                return self.tr("field label base")

        # Display
        if role == Qt.ItemDataRole.DisplayRole:
            if index.column() in [0,1]:
                return self.dataVolumicNames[index.row()][index.column()]

        # CheckState
        elif role == Qt.ItemDataRole.CheckStateRole:
            if index.column() == 2:
                if self.dataVolumicNames[index.row()][index.column()] == 'on':
                    return Qt.CheckState.Checked
                else:
                    return Qt.CheckState.Unchecked

        return


    def flags(self, index):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled
        elif index.column() == [0,1]:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
        else:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable


    def headerData(self, section, orientation, role):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            return self.headers[section]
        return


    def setData(self, index, value, role):
        #
        if index.column() == 0:
            self.dataVolumicNames[index.row()][index.column()] = \
                        str(value)
            vname = self.dataVolumicNames[index.row()][0]

        elif index.column() == 1:
            labelv = str(value)
            self.dataVolumicNames[index.row()][index.column()] = labelv
            name = self.dataVolumicNames[index.row()][0]

        elif index.column() == 2:
            v = int(value)
            if v == Qt.CheckState.Unchecked:
                status = "off"
                self.dataVolumicNames[index.row()][index.column()] = "off"
            else:
                status = "on"
                self.dataVolumicNames[index.row()][index.column()] = "on"

            vname = self.dataVolumicNames[index.row()][0]
            self.model.setComputeVolStatusFromName(vname, status)
            vname = self.dataVolumicNames[index.row()][1]
            if vname:
                self.model.setComputeVolStatusFromName(vname, status)

        self.dataChanged.emit(index, index)
        return True


#-------------------------------------------------------------------------------
# StandarItemModel for boundaries variables names
#-------------------------------------------------------------------------------

class StandardItemModelBoundariesNames(QStandardItemModel):
    def __init__(self, model):
        """
        """
        QStandardItemModel.__init__(self)

        self.headers = [self.tr("Variable Name (Mean value)"),
                        self.tr("Variable Name (Variance)"),
                        self.tr("Active")]
        self.setColumnCount(len(self.headers))
        self.model = model
        self.initData()


    def initData(self):

        self.dataBoundariesNames = []
        vnames = self.model.getVariablesNamesBoundary()
        for vname in vnames:
            if vname[0:5] == "mean_":
                labelv = "var_" + vname[5:]
                compute = self.model.getComputeBoundaryStatusFromName(vname)
                line = [vname, labelv, compute]
            elif vname[0:4] == "var_":
                compute = self.model.getComputeBoundaryStatusFromName(vname)
                continue # group with mean
            else:
                labelv = ""
                compute = self.model.getComputeBoundaryStatusFromName(vname)
                line = [vname, labelv, compute]

            row = self.rowCount()
            self.setRowCount(row+1)
            self.dataBoundariesNames.append(line)


    def data(self, index, role):

        if not index.isValid():
            return

        # ToolTips
        if role == Qt.ItemDataRole.ToolTipRole:
            if index.column() in [0, 1]:
                return self.tr("field label base")

        # Display
        if role == Qt.ItemDataRole.DisplayRole:
            if index.column() in [0,1]:
                return self.dataBoundariesNames[index.row()][index.column()]

        # CheckState
        elif role == Qt.ItemDataRole.CheckStateRole:
            if index.column() ==2:
                if self.dataBoundariesNames[index.row()][index.column()] == 'on':
                    return Qt.CheckState.Checked
                else:
                    return Qt.CheckState.Unchecked

        return


    def flags(self, index):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled
        elif index.column() == 0:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
        else:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsUserCheckable


    def headerData(self, section, orientation, role):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            return self.headers[section]
        return


    def setData(self, index, value, role):

        if index.column() == 0:
            self.dataBoundariesNames[index.row()][index.column()] = \
                        str(value)
            vname = self.dataBoundariesNames[index.row()][0]

        elif index.column() == 1:
            labelv = str(value)
            self.dataBoundariesNames[index.row()][index.column()] = labelv
            name = self.dataBoundariesNames[index.row()][0]

        elif index.column() == 2:
            v = int(value)
            if v == Qt.CheckState.Unchecked:
                status = "off"
                self.dataBoundariesNames[index.row()][index.column()] = "off"
            else:
                status = "on"
                self.dataBoundariesNames[index.row()][index.column()] = "on"

            vname = self.dataBoundariesNames[index.row()][0]
            self.model.setComputeBoundaryStatusFromName(vname, status)
            vname = self.dataBoundariesNames[index.row()][1]
            if vname:
                self.model.setComputeBoundaryStatusFromName(vname, status)

        self.dataChanged.emit(index, index)
        return True


#-------------------------------------------------------------------------------
# Main class
#-------------------------------------------------------------------------------

class LagrangianStatisticsView(QWidget, Ui_LagrangianStatisticsForm):
    """
    """

    def __init__(self, parent, case):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_LagrangianStatisticsForm.__init__(self)
        self.setupUi(self)

        self.case = case
        self.notebook = NotebookModel(self.case)
        self.case.undoStopGlobal()
        self.model = LagrangianStatisticsModel(self.case)

        self.checkBoxISUIST.clicked.connect(self.slotISUIST)

        self.groupBoxISTALA.clicked.connect(self.slotISTALA)
        self.lineEditIDSTNT.editingFinished.connect(self.slotIDSTNT)
        self.lineEditNSTIST.editingFinished.connect(self.slotNSTIST)

        self.groupBoxIENSI3.clicked.connect(self.slotIENSI3)

        self.lineEditNBCLST.configure('integer', min=0)
        self.lineEditNBCLST.setNotebookModel(self.notebook)
        self.lineEditNBCLST.bind(
            lambda: self.model.getGroupOfParticlesValue(),
            lambda v: self.model.setGroupOfParticlesValue(v))

        self.lineEditIDSTNT.configure('integer', min=0, exclusive_min=True)
        self.lineEditIDSTNT.setNotebookModel(self.notebook)
        self.lineEditIDSTNT.bind(self.model.getIterationStart,
                                 self.model.setIterationStart)
        self.lineEditNSTIST.configure('integer', min=0)
        self.lineEditNSTIST.setNotebookModel(self.notebook)
        self.lineEditNSTIST.bind(self.model.getIterSteadyStart,
                                 self.model.setIterSteadyStart)
        self.lineEditSEUIL.configure('real', min=0.0)
        self.lineEditSEUIL.setNotebookModel(self.notebook)
        self.lineEditSEUIL.bind(lambda: self.model.getThresholdValue(),
                                lambda v: self.model.setThresholdValue(v))

        # initialize Widgets
        status = self.model.getRestartStatisticsStatus()
        if status == "on":
            self.checkBoxISUIST.setChecked(True)
        else:
            self.checkBoxISUIST.setChecked(False)

        self.lineEditNBCLST.refresh()

        self.lineEditIDSTNT.refresh()

        self.lineEditNSTIST.refresh()

        self.lineEditSEUIL.refresh()

        # volume
        status = self.model.getVolumeStatisticsStatus()
        if status == "on":
            self.groupBoxISTALA.setChecked(True)
        else:
            self.groupBoxISTALA.setChecked(False)
        self.slotISTALA()

        # boundary
        status = self.model.getBoundaryStatisticsStatus()
        if status == "on":
            self.groupBoxIENSI3.setChecked(True)
        else:
            self.groupBoxIENSI3.setChecked(False)
        self.slotIENSI3()

        self.case.undoStartGlobal()


    def _initVolumicNames(self):
        """
        Initialize names for volumic statistics.
        """
        self.modelVolumicNames = StandardItemModelVolumicNames(self.model)

        self.tableViewVolumicNames.setModel(self.modelVolumicNames)
        self.tableViewVolumicNames.setAlternatingRowColors(True)
        self.tableViewVolumicNames.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectItems)
        self.tableViewVolumicNames.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.tableViewVolumicNames.setEditTriggers(QAbstractItemView.EditTrigger.DoubleClicked)
        self.tableViewVolumicNames.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)


    def _initBoundariesNames(self):
        """
        Initialize names for volumic statistics.
        """
        self.modelBoundariesNames = StandardItemModelBoundariesNames(self.model)

        self.tableViewBoundariesNames.setModel(self.modelBoundariesNames)
        self.tableViewBoundariesNames.setAlternatingRowColors(True)
        self.tableViewBoundariesNames.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectItems)
        self.tableViewBoundariesNames.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.tableViewBoundariesNames.setEditTriggers(QAbstractItemView.EditTrigger.DoubleClicked)
        self.tableViewBoundariesNames.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)


    @Slot()
    def slotISUIST(self):
        """
        Input ISUIST.
        """
        if self.checkBoxISUIST.isChecked():
            status = "on"
        else:
            status = "off"
        self.model.setRestartStatisticsStatus(status)


    @Slot()
    def slotISTALA(self):
        """
        Input ISTALA.
        """
        if self.groupBoxISTALA.isChecked():

            self.model.setVolumeStatisticsStatus("on")
            self._initVolumicNames()

        else:

            self.model.setVolumeStatisticsStatus("off")
            if hasattr(self, "modelVolumicNames"):
                del self.modelVolumicNames


    @Slot()
    def slotIDSTNT(self):
        """
        Input IDSTNT: the start of steady statistics may not be before.
        """
        value = self.lineEditIDSTNT.value()
        if value is not None and value > self.model.getIterSteadyStart():
            self.lineEditNSTIST.setText(str(value))


    @Slot()
    def slotNSTIST(self):
        """
        Input NSTIST: the start of statistics may not be after.
        """
        value = self.lineEditNSTIST.value()
        if value is not None and value < self.model.getIterationStart():
            self.lineEditIDSTNT.setText(str(value))


    @Slot()
    def slotIENSI3(self):
        """
        Input IENSI3.
        """
        if self.groupBoxIENSI3.isChecked():

            self.model.setBoundaryStatisticsStatus("on")
            self._initBoundariesNames()

        else:

            self.model.setBoundaryStatisticsStatus("off")
            if hasattr(self, "modelBoundariesNames"):
                del self.modelBoundariesNames


    @Slot(str)
    def slotNSTBOR(self, text):
        """
        Input NSTBOR.
        """
        if self.lineEditNSTBOR.validator().state == QValidator.State.Acceptable:
            value = int(text)
            self.model.setIterationStartBoundary(value)


#-------------------------------------------------------------------------------
# Testing part
#-------------------------------------------------------------------------------


if __name__ == "__main__":
    pass


#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

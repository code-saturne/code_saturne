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
This module defines the 'Time step control' page.

This module contains the following classes :
- ValueDelegate
- StandardItemModelCourantFourier
- TimeStepView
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
from code_saturne.gui.base.QtPage import ComboModel, DoubleValidator
from code_saturne.gui.base.QtPage import from_qvariant
from code_saturne.gui.case.TimeStep import Ui_TimeStep
from code_saturne.model.TimeStepModelNeptune import TimeStepModel

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("TimeStepView")
log.setLevel(GuiParam.DEBUG)


#-------------------------------------------------------------------------------
# Line edit delegate for the value
#-------------------------------------------------------------------------------

class ValueDelegate(QItemDelegate):
    def __init__(self, parent=None):
        super(ValueDelegate, self).__init__(parent)
        self.parent = parent


    def createEditor(self, parent, option, index):
        editor = QLineEdit(parent)
        v = DoubleValidator(editor, min=0.)
        editor.setValidator(v)
        return editor


    def setEditorData(self, editor, index):
        editor.setAutoFillBackground(True)
        value = str(index.model().data(index, Qt.ItemDataRole.DisplayRole))
        editor.setText(value)


    def setModelData(self, editor, model, index):
        if not editor.isModified():
            return
        if editor.validator().state == QValidator.State.Acceptable:
            value = from_qvariant(editor.text(), float)
            for idx in self.parent.selectionModel().selectedIndexes():
                if idx.column() == index.column():
                    model.setData(idx, value, Qt.ItemDataRole.DisplayRole)


#-------------------------------------------------------------------------------
# StandardItemModelCourantFourier class
#-------------------------------------------------------------------------------

class StandardItemModelCourantFourier(QStandardItemModel):

    def __init__(self, mdl):
        """
        """
        QStandardItemModel.__init__(self)

        self.headers = [ self.tr("Field label"),
                         self.tr("Maximum Courant"),
                         self.tr("Maximum Fourier")]

        self.setColumnCount(len(self.headers))

        self.tooltip = []

        self._data = []
        self.mdl = mdl


    def data(self, index, role):
        if not index.isValid():
            return None

        if role == Qt.ItemDataRole.ToolTipRole:
            return None

        elif role == Qt.ItemDataRole.DisplayRole:
            data = self._data[index.row()][index.column()]
            if data:
                return data
            else:
                return None

        elif role == Qt.ItemDataRole.TextAlignmentRole:
            return Qt.AlignmentFlag.AlignCenter

        return None


    def flags(self, index):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled
        if index.column() == 0 :
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
        else:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEditable


    def headerData(self, section, orientation, role):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            return self.headers[section]
        return None


    def setData(self, index, value, role):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled

        row = index.row()
        col = index.column()
        FieldId = row + 1

        # Maximum courant
        if col == 1:
            new_pvalue = from_qvariant(value, float)
            self._data[row][col] = new_pvalue
            self.mdl.setMaxCourant(FieldId, new_pvalue)

        # Maximum fourier
        elif col == 2:
            new_pvalue = from_qvariant(value, float)
            self._data[row][col] = new_pvalue
            self.mdl.setMaxFourier(FieldId,new_pvalue)

        self.dataChanged.emit(index, index)
        return True


    def getData(self, index):
        row = index.row()
        return self._data[row]


    def newItem(self, fieldId):
        """
        Add/load a field in the model.
        """
        row = self.rowCount()
        field = self.mdl.mainFieldsModel.getFieldFromId(fieldId)

        label   = field.label
        courant = self.mdl.getMaxCourant(fieldId)
        fourier = self.mdl.getMaxFourier(fieldId)

        field = [label, courant, fourier]

        self._data.append(field)
        self.setRowCount(row+1)


#-------------------------------------------------------------------------------
# TimeStepView class
#-------------------------------------------------------------------------------

class TimeStepView(QWidget, Ui_TimeStep):
    """
    Time step control layout.
    """
    def __init__(self, parent, case):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_TimeStep.__init__(self)
        self.setupUi(self)

        self.case = case
        self.notebook = NotebookModel(self.case)
        self.case.undoStopGlobal()
        self.mdl = TimeStepModel(self.case)

        # Combo box models

        self.modelTimeStepOption = ComboModel(self.comboBoxTimeStepOption, 3, 1)
        self.modelTimeStepOption.addItem(self.tr("Constant"), "constant")
        self.modelTimeStepOption.addItem(self.tr("Adaptive"), "uniform")
        self.modelTimeStepOption.addItem(self.tr("Steady"), "steady")

        self.modelTimeStop = ComboModel(self.comboBoxTimeStopType, 2, 1)
        self.modelTimeStop.addItem(self.tr("Number of time steps"), "iteration")
        self.modelTimeStop.addItem(self.tr("Time analysis (s)"), "time")

        self.lineEditReferenceTimeStep.configure('real',
                                                 min=0.0, exclusive_min=True)
        self.lineEditReferenceTimeStep.setNotebookModel(self.notebook)
        defaults = self.mdl.defaultValues()
        self.lineEditReferenceTimeStep.bind(
            lambda: self.mdl.getTimeStep(),
            lambda v: self.mdl.setTimeStep(v),
            default=defaults['reference_time_step'])
        self.lineEditNumberTimeStep.configure('integer',
                                              min=0, exclusive_min=True)
        self.lineEditNumberTimeStep.setNotebookModel(self.notebook)
        self.lineEditNumberTimeStep.bind(
            lambda: self.mdl.getTimeStepsNumber(),
            lambda v: self.mdl.setTimeStepsNumber(v),
            default=defaults['iterations'])
        self.lineEditTimeAnalysis.configure('real')
        self.lineEditTimeAnalysis.setNotebookModel(self.notebook)
        self.lineEditTimeAnalysis.bind(lambda: self.mdl.getMaximumTime(),
                                       lambda v: self.mdl.setMaximumTime(v),
                                       default=defaults['maximum_time'])
        self.lineEditDtMin.configure('real', min=0.0, exclusive_min=True)
        self.lineEditDtMin.setNotebookModel(self.notebook)
        self.lineEditDtMin.bind(lambda: self.mdl.getMinDtDt0Variation(),
                                lambda v: self.mdl.setMinDtDt0Variation(v),
                                default=defaults['dtdt0_min'])
        self.lineEditDtMax.configure('real', min=0.0, exclusive_min=True)
        self.lineEditDtMax.setNotebookModel(self.notebook)
        self.lineEditDtMax.bind(lambda: self.mdl.getMaxDtDt0Variation(),
                                lambda v: self.mdl.setMaxDtDt0Variation(v),
                                default=defaults['dtdt0_max'])
        self.lineEditDtIncreasingMax.configure('real',
                                               min=0.0, exclusive_min=True)
        self.lineEditDtIncreasingMax.setNotebookModel(self.notebook)
        self.lineEditDtIncreasingMax.bind(
            lambda: self.mdl.getMaxDtVariationIncreasing(),
            lambda v: self.mdl.setMaxDtVariationIncreasing(v),
            default=defaults['dt_max_increasing_variation'])
        self.lineEditDtDecreasingMax.configure('real',
                                               min=0.0, exclusive_min=True)
        self.lineEditDtDecreasingMax.setNotebookModel(self.notebook)
        self.lineEditDtDecreasingMax.bind(
            lambda: self.mdl.getMaxDtVariationDecreasing(),
            lambda v: self.mdl.setMaxDtVariationDecreasing(v),
            default=defaults['dt_max_decreasing_variation'])

        # tableViewCourantFourier

        self.tableModelCourantFourier = StandardItemModelCourantFourier(self.mdl)
        self.tableViewCourantFourier.setModel(self.tableModelCourantFourier)
        self.tableViewCourantFourier.resizeColumnsToContents()
        self.tableViewCourantFourier.resizeRowsToContents()
        self.tableViewCourantFourier.verticalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.tableViewCourantFourier.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.tableViewCourantFourier.horizontalHeader().setSectionResizeMode(0,QHeaderView.ResizeMode.Stretch)
        self.tableViewCourantFourier.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.tableViewCourantFourier.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)

        delegateMaxFourier = ValueDelegate(self.tableViewCourantFourier)
        delegateMaxCourant = ValueDelegate(self.tableViewCourantFourier)

        self.tableViewCourantFourier.setItemDelegateForColumn(1, delegateMaxFourier)
        self.tableViewCourantFourier.setItemDelegateForColumn(2, delegateMaxCourant)

        # Connect signals to slots
        self.comboBoxTimeStepOption.activated[int].connect(self.slotTimeStepOption)
        self.comboBoxTimeStopType.activated[int].connect(self.slotTimeStop)
        self.tableModelCourantFourier.dataChanged.connect(self.dataChanged)

        # Initialize widget
        self.initializeVariables()

        self.case.undoStartGlobal()


    def dataChanged(self, topLeft, bottomRight):
        for row in range(topLeft.row(), bottomRight.row()+1):
            self.tableViewCourantFourier.resizeRowToContents(row)
        for col in range(topLeft.column(), bottomRight.column()+1):
            self.tableViewCourantFourier.resizeColumnToContents(col)


    @Slot(int)
    def slotTimeStepOption(self, idx):
        """
        INPUT time option
        """
        text = self.comboBoxTimeStepOption.currentText()
        model = self.modelTimeStepOption.dicoV2M[text]
        self.mdl.setTimePassingChoice(model)
        self.initializeVariables()


    @Slot(int)
    def slotTimeStop(self, idx):
        """
        INPUT time stop option
        """
        text = self.comboBoxTimeStopType.currentText()
        model = self.modelTimeStop.dicoV2M[text]
        self.mdl.setTimeStopChoice(model)

        if model == "time" :
            self.lineEditNumberTimeStep.hide()
            self.lineEditTimeAnalysis.show()
            self.lineEditTimeAnalysis.refresh()
        else :
            self.lineEditNumberTimeStep.show()
            self.lineEditNumberTimeStep.refresh()
            self.lineEditTimeAnalysis.hide()


    def initializeVariables(self):
        """
        Initialize when a timee step option is choosen
        """
        self.lineEditReferenceTimeStep.refresh()

        model = self.mdl.getTimePassingChoice()
        self.modelTimeStepOption.setItem(str_model = model)

        if model == "constant" or model == "steady":
            self.groupBoxAdvancedParameters.hide()
            self.groupBoxCourantFourierParameters.hide()
        else :
            self.groupBoxAdvancedParameters.show()
            self.groupBoxCourantFourierParameters.show()

            self.lineEditDtMin.refresh()

            self.lineEditDtMax.refresh()

            self.lineEditDtIncreasingMax.refresh()

            self.lineEditDtDecreasingMax.refresh()

            if (self.tableModelCourantFourier.rowCount() <= 0) :
                for fieldId in self.mdl.mainFieldsModel.getFieldIdList():
                    self.tableModelCourantFourier.newItem(fieldId)

        model = self.mdl.getTimeStopChoice()
        self.modelTimeStop.setItem(str_model = model)

        if model == "time" :
            self.lineEditNumberTimeStep.hide()
            self.lineEditTimeAnalysis.show()
            self.lineEditTimeAnalysis.refresh()
        else :
            self.lineEditNumberTimeStep.show()
            self.lineEditNumberTimeStep.refresh()
            self.lineEditTimeAnalysis.hide()


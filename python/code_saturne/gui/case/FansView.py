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
"""

#-------------------------------------------------------------------------------
# Library modules import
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
from code_saturne.gui.base.QtPage import RegExpValidator, IntValidator, DoubleValidator
from code_saturne.gui.base.QtPage import ComboModel, from_qvariant
from code_saturne.gui.case.FansForm import Ui_FansForm
from code_saturne.model.FansModel import FansModel
from code_saturne.gui.case.FacesSelectionView import StandardItemModelFaces

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("FansView")
log.setLevel(GuiParam.DEBUG)


#-------------------------------------------------------------------------------
# Line edit delegate for index
#-------------------------------------------------------------------------------

class LineEditDelegateIndex(QItemDelegate):
    """
    Use of a QLineEdit in the table.
    """
    def __init__(self, parent=None):
        QItemDelegate.__init__(self, parent)


    def createEditor(self, parent, option, index):
        editor = QLineEdit(parent)
        validator = IntValidator(editor, min=0)
        editor.setValidator(validator)
        editor.installEventFilter(self)
        return editor


    def setEditorData(self, editor, index):
        editor.setAutoFillBackground(True)
        value = str(index.model().data(index, Qt.ItemDataRole.DisplayRole))
        editor.setText(value)


    def setModelData(self, editor, model, index):
        if editor.validator().state == QValidator.State.Acceptable:
            value = int(editor.text())
            model.setData(index, value, Qt.ItemDataRole.DisplayRole)


#-------------------------------------------------------------------------------
# Line edit delegate for float
#-------------------------------------------------------------------------------

class LineEditDelegateFloat(QItemDelegate):
    """
    Use of a QLineEdit in the table.
    """
    def __init__(self, parent=None):
        QItemDelegate.__init__(self, parent)


    def createEditor(self, parent, option, index):
        editor = QLineEdit(parent)
        validator = DoubleValidator(editor)
        editor.setValidator(validator)
        editor.installEventFilter(self)
        return editor


    def setEditorData(self, editor, index):
        editor.setAutoFillBackground(True)
        value = str(index.model().data(index, Qt.ItemDataRole.DisplayRole))
        editor.setText(value)


    def setModelData(self, editor, model, index):
        if editor.validator().state == QValidator.State.Acceptable:
            value = from_qvariant(editor.text(), float)
            model.setData(index, value, Qt.ItemDataRole.DisplayRole)


#-------------------------------------------------------------------------------
# Combo box delegate for mesh dimension
#-------------------------------------------------------------------------------

class MeshDimDelegate(QItemDelegate):
    """
    Use of a combo box in the table.
    """
    def __init__(self, parent, mdl):
        super(MeshDimDelegate, self).__init__(parent)
        self.parent   = parent
        self.mdl      = mdl

    def createEditor(self, parent, option, index):
        editor = QComboBox(parent)
        self.modelCombo = ComboModel(editor, 1, 1)
        editor.installEventFilter(self)
        return editor


    def setEditorData(self, comboBox, index):
        self.modelCombo.addItem(self.tr("2D"), "2")
        self.modelCombo.addItem(self.tr("3D"), "3")


    def setModelData(self, comboBox, model, index):
        txt = str(comboBox.currentText())
        value = self.modelCombo.dicoV2M[txt]
        model.setData(index, value, Qt.ItemDataRole.DisplayRole)


#-------------------------------------------------------------------------------
# Model class
#-------------------------------------------------------------------------------

class StandardItemModelFans(QStandardItemModel):

    def __init__(self, mdl=None):
        """
        """
        QStandardItemModel.__init__(self)

        self.mdl = mdl

        self.headers = [self.tr("Fan id"),
                        self.tr("Mesh dimension"),
                        self.tr("Fan radius"),
                        self.tr("Hub radius"),
                        self.tr("Axial torque"),
                        self.tr("Blade radius")]

        self.tooltip = [self.tr("Fan id"),
                        self.tr("Mesh dimension"),
                        self.tr("Fan radius"),
                        self.tr("Hub radius"),
                        self.tr("Axial torque"),
                        self.tr("Blade radius")]

        self.setColumnCount(len(self.headers))

        self._data = []


    def data(self, index, role):
        if not index.isValid():
            return None

        if role == Qt.ItemDataRole.ToolTipRole:
            return self.tooltip[index.column()]

        if role == Qt.ItemDataRole.DisplayRole:
            row = index.row()
            col = index.column()
            return self._data[row][col]

        return None


    def flags(self, index):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled
        if index.column() == 0:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
        else:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEditable


    def headerData(self, section, orientation, role):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            return self.headers[section]
        return None


    def setData(self, index, value, role):
        row = index.row()
        col = index.column()

        if col == 0:
            new_code = int(value)
            self._data[row][col] = new_code
        elif col == 1:
            criteria = str(value)
            self._data[row][col] = criteria
            self.mdl.setFanMeshDimension(row, criteria)
        elif col == 2:
            criteria = str(value)
            self._data[row][col] = criteria
            self.mdl.setFanProperty(row, "fan_radius", criteria)
        elif col == 3:
            criteria = str(value)
            self._data[row][col] = criteria
            self.mdl.setFanProperty(row, "hub_radius", criteria)
        elif col == 4:
            criteria = str(value)
            self._data[row][col] = criteria
            self.mdl.setFanProperty(row, "axial_torque", criteria)
        elif col == 5:
            criteria = str(value)
            self._data[row][col] = criteria
            self.mdl.setFanProperty(row, "blades_radius", criteria)

        self.dataChanged.emit(index, index)
        return True


    def getData(self, index):
        row = index.row()
        return self._data[row]


    def addItem(self, idx):
        """
        Add an item in the QListView.
        """
        row = self.rowCount()
        crit = self.mdl.getFanMeshDimension(idx)
        fr   = self.mdl.getFanProperty(row, "fan_radius")
        hr   = self.mdl.getFanProperty(row, "hub_radius")
        at   = self.mdl.getFanProperty(row, "axial_torque")
        br   = self.mdl.getFanProperty(row, "blades_radius")
        fan = [idx, crit, fr, hr, at, br]
        self._data.append(fan)
        self.setRowCount(row+1)


    def delItem(self, row):
        """
        Delete an item from the QTableView.
        """
        del self._data[row]
        row = self.rowCount()
        self.setRowCount(row-1)
        for id in range(0, len(self.mdl.getFanList())):
            self._data[id][0] = id


#-------------------------------------------------------------------------------
# Main class
#-------------------------------------------------------------------------------
class FansView(QWidget, Ui_FansForm):
    """
    """
    def __init__(self, parent, case):
        """
        Constructor.
        """
        QWidget.__init__(self, parent)
        Ui_FansForm.__init__(self)
        self.setupUi(self)

        self.case = case
        self.notebook = NotebookModel(self.case)
        self.case.undoStopGlobal()
        self.mdl = FansModel(self.case)

        # tableView fans
        self.fansModel = StandardItemModelFans(self.mdl)
        self.tableViewFans.setModel(self.fansModel)
        self.tableViewFans.setAlternatingRowColors(True)
        self.tableViewFans.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.tableViewFans.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)

        delegateIdx = LineEditDelegateIndex(self.tableViewFans)
        self.tableViewFans.setItemDelegateForColumn(0, delegateIdx)

        delegateMeshDim = MeshDimDelegate(self, self.tableViewFans)
        self.tableViewFans.setItemDelegateForColumn(1, delegateMeshDim)

        delegateFanRadius = LineEditDelegateFloat(self.tableViewFans)
        self.tableViewFans.setItemDelegateForColumn(2, delegateFanRadius)

        delegateHubRadius = LineEditDelegateFloat(self.tableViewFans)
        self.tableViewFans.setItemDelegateForColumn(3, delegateHubRadius)

        delegateAxialTorque = LineEditDelegateFloat(self.tableViewFans)
        self.tableViewFans.setItemDelegateForColumn(4, delegateAxialTorque)

        delegateBladeRadius = LineEditDelegateFloat(self.tableViewFans)
        self.tableViewFans.setItemDelegateForColumn(5, delegateBladeRadius)

        self.tableViewFans.resizeColumnsToContents()
        self.tableViewFans.resizeRowsToContents()
        self.tableViewFans.horizontalHeader().setSectionResizeMode(5,QHeaderView.ResizeMode.Stretch)

        self.lineEditInletX.configure('real')
        self.lineEditInletX.setNotebookModel(self.notebook)
        self.lineEditInletX.bind(
            lambda: self.mdl.getFanProperty(
                self.tableViewFans.currentIndex().row(), "inlet_axis_x"),
            lambda v: self.mdl.setFanProperty(
                self.tableViewFans.currentIndex().row(), "inlet_axis_x", v))
        self.lineEditInletY.configure('real')
        self.lineEditInletY.setNotebookModel(self.notebook)
        self.lineEditInletY.bind(
            lambda: self.mdl.getFanProperty(
                self.tableViewFans.currentIndex().row(), "inlet_axis_y"),
            lambda v: self.mdl.setFanProperty(
                self.tableViewFans.currentIndex().row(), "inlet_axis_y", v))
        self.lineEditInletZ.configure('real')
        self.lineEditInletZ.setNotebookModel(self.notebook)
        self.lineEditInletZ.bind(
            lambda: self.mdl.getFanProperty(
                self.tableViewFans.currentIndex().row(), "inlet_axis_z"),
            lambda v: self.mdl.setFanProperty(
                self.tableViewFans.currentIndex().row(), "inlet_axis_z", v))
        self.lineEditOutletX.configure('real')
        self.lineEditOutletX.setNotebookModel(self.notebook)
        self.lineEditOutletX.bind(
            lambda: self.mdl.getFanProperty(
                self.tableViewFans.currentIndex().row(), "outlet_axis_x"),
            lambda v: self.mdl.setFanProperty(
                self.tableViewFans.currentIndex().row(), "outlet_axis_x", v))
        self.lineEditOutletY.configure('real')
        self.lineEditOutletY.setNotebookModel(self.notebook)
        self.lineEditOutletY.bind(
            lambda: self.mdl.getFanProperty(
                self.tableViewFans.currentIndex().row(), "outlet_axis_y"),
            lambda v: self.mdl.setFanProperty(
                self.tableViewFans.currentIndex().row(), "outlet_axis_y", v))
        self.lineEditOutletZ.configure('real')
        self.lineEditOutletZ.setNotebookModel(self.notebook)
        self.lineEditOutletZ.bind(
            lambda: self.mdl.getFanProperty(
                self.tableViewFans.currentIndex().row(), "outlet_axis_z"),
            lambda v: self.mdl.setFanProperty(
                self.tableViewFans.currentIndex().row(), "outlet_axis_z", v))
        self.lineEditCoefX.configure('real')
        self.lineEditCoefX.setNotebookModel(self.notebook)
        self.lineEditCoefX.bind(
            lambda: self.mdl.getFanProperty(
                self.tableViewFans.currentIndex().row(), "curve_coeffs_x"),
            lambda v: self.mdl.setFanProperty(
                self.tableViewFans.currentIndex().row(), "curve_coeffs_x", v))
        self.lineEditCoefY.configure('real')
        self.lineEditCoefY.setNotebookModel(self.notebook)
        self.lineEditCoefY.bind(
            lambda: self.mdl.getFanProperty(
                self.tableViewFans.currentIndex().row(), "curve_coeffs_y"),
            lambda v: self.mdl.setFanProperty(
                self.tableViewFans.currentIndex().row(), "curve_coeffs_y", v))
        self.lineEditCoefZ.configure('real')
        self.lineEditCoefZ.setNotebookModel(self.notebook)
        self.lineEditCoefZ.bind(
            lambda: self.mdl.getFanProperty(
                self.tableViewFans.currentIndex().row(), "curve_coeffs_z"),
            lambda v: self.mdl.setFanProperty(
                self.tableViewFans.currentIndex().row(), "curve_coeffs_z", v))

        # Connections
        self.pushButtonAddSFan.clicked.connect(self.slotAddFan)
        self.pushButtonDeleteFan.clicked.connect(self.slotDeleteFan)
        self.tableViewFans.pressed[QModelIndex].connect(self.slotSelectFan)

        if self.mdl.getFanList() != None:
            for i in range(len(self.mdl.getFanList())):
                self.fansModel.addItem(i)

        self.groupBoxFanOption.hide()
        self.case.undoStartGlobal()


    @Slot()
    def slotAddFan(self):
        """
        Add a fan to list
        """
        self.mdl.addFan()
        self.fansModel.addItem(len(self.mdl.getFanList()) -1)
        self.tableViewFans.clearSelection()
        self.groupBoxFanOption.hide()


    @Slot()
    def slotDeleteFan(self):
        """
        Delete the selected fan from the list
        """
        idx = self.tableViewFans.currentIndex().row()
        self.mdl.delFan(idx)
        self.fansModel.delItem(idx)
        self.tableViewFans.clearSelection()
        self.groupBoxFanOption.hide()


    @Slot("QModelIndex")
    def slotSelectFan(self, index):
        """
        Return the selected item from the list.
        """
        self.groupBoxFanOption.show()

        row = index.row()
        log.debug("slotSelectFan -> %s" % (row,))
        self.lineEditInletX.refresh()
        self.lineEditInletY.refresh()
        self.lineEditInletZ.refresh()
        self.lineEditOutletX.refresh()
        self.lineEditOutletY.refresh()
        self.lineEditOutletZ.refresh()
        self.lineEditCoefX.refresh()
        self.lineEditCoefY.refresh()
        self.lineEditCoefZ.refresh()


#-------------------------------------------------------------------------------
# Testing part
#-------------------------------------------------------------------------------

if __name__ == "__main__":
    import sys
    app = QApplication(sys.argv)
    FanView = FanView(app)
    FanView.show()
    sys.exit(app.exec())

#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

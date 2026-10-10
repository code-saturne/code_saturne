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
- StandardItemModelPrepro
- StandardItemModelThinWall
- StandardItemModelExtrude
- PreprocessingView
"""

#-------------------------------------------------------------------------------
# Standard modules
#-------------------------------------------------------------------------------

import os, sys, logging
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

from code_saturne.model.Common import GuiParam, GuiLabelManager
from code_saturne.model.NotebookModel import NotebookModel
from code_saturne.gui.base.QtPage import ComboModel, DoubleValidator, RegExpValidator, IntValidator
from code_saturne.gui.base.QtPage import from_qvariant
from code_saturne.gui.case.PreprocessingForm import Ui_PreprocessingForm
from code_saturne.model.SolutionDomainModel import RelOrAbsPath, MeshModel, SolutionDomainModel
from code_saturne.model.SolutionDomainModel import PreproPipelineModel, PreproOperationsPipeline
from code_saturne.model.Common import LABEL_LENGTH_MAX
from code_saturne.gui.case.SolutionDomainView import MeshNumberDelegate
from code_saturne.gui.case.FacesSelectionView import StandardItemModelFaces

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("PreprocessingView")
log.setLevel(GuiParam.DEBUG)

#-------------------------------------------------------------------------------
# Line edit delegate for selection
#-------------------------------------------------------------------------------

class LineEditDelegateSelector(QItemDelegate):
    """
    Use of a QLineEdit in the table.
    """
    def __init__(self, parent=None):
        QItemDelegate.__init__(self, parent)


    def createEditor(self, parent, option, index):
        editor = QLineEdit(parent)

        # Autocompletion
        GuiLM = GuiLabelManager()
        comp_list = GuiLM.getCompleter("mesh_selection")
        comp_list += GuiLM.getCompleter("mesh_normal")
        _m = QStringListModel()
        _m.setStringList(comp_list)

        completer = QCompleter()
        completer.setModel(_m)

        editor.setCompleter(completer)

        # Validator
        validator =  RegExpValidator(editor, QRegularExpression("[ -~]*"))
        editor.setValidator(validator)

        return editor


    def setEditorData(self, lineEdit, index):
        value = str(index.model().data(index, Qt.ItemDataRole.DisplayRole))
        lineEdit.setText(value)


    def setModelData(self, lineEdit, model, index):
        value = lineEdit.text()
        model.setData(index, value, Qt.ItemDataRole.DisplayRole)


#-------------------------------------------------------------------------------
# Line edit delegate for float (thickness and reason)
#-------------------------------------------------------------------------------

class FloatDelegate(QItemDelegate):
    def __init__(self, parent=None):
        super(FloatDelegate, self).__init__(parent)


    def createEditor(self, parent, option, index):
        editor = QLineEdit(parent)
        validator = DoubleValidator(editor, min=0.)
        validator.setExclusiveMin(True)
        editor.setValidator(validator)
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
# Line edit delegate for integer
#-------------------------------------------------------------------------------

class IntDelegate(QItemDelegate):
    def __init__(self, parent=None):
        super(IntDelegate, self).__init__(parent)


    def createEditor(self, parent, option, index):
        editor = QLineEdit(parent)
        validator = IntValidator(editor, min=0)
        validator.setExclusiveMin(True)
        editor.setValidator(validator)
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
# StandardItemModelExtrude class
#-------------------------------------------------------------------------------

class StandardItemModelExtrude(QStandardItemModel):

    def __init__(self, parent, modelPipeline):
        """
        Standard item model for extrusion subsets.
        """
        super().__init__()

        self.headers = [ self.tr("zone id"),
                         self.tr("n layers"),
                         self.tr("total thickness"),
                         self.tr("expansion factor"),
                         self.tr("selector")]

        self.setColumnCount(len(self.headers))
        self.parent_widget = parent

        self._data  = []
        self.pipeline = modelPipeline
        self.current_op_idx = -1


    def loadOperation(self, op_idx):
        """
        Load subsets for the operation at index op_idx.
        """
        self.current_op_idx = op_idx
        self._data = []
        self.setRowCount(0)

        if op_idx < 0:
            return

        op = self.pipeline.getOp(op_idx)
        if op is None or op.get('op_type') not in ('extrude', 'boundary_layer'):
            return

        subsets = op.get('subsets', [])
        for i, s in enumerate(subsets):
            name = str(s.get('name', i + 1))
            nlayer = s.get('layers_number', 2)
            thick = s.get('thickness', 1.0)
            reason = s.get('reason', 1.5)
            support = s.get('selector', 'all[]')
            self._data.append([name, nlayer, thick, reason, support])

        self.setRowCount(len(self._data))


    def data(self, index, role):
        if not index.isValid():
            return None

        if role == Qt.ItemDataRole.ToolTipRole:
            return None

        elif role == Qt.ItemDataRole.DisplayRole:
            data = self._data[index.row()][index.column()]
            if data is not None:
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
            return Qt.ItemFlag.ItemIsSelectable
        else:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEditable


    def headerData(self, section, orientation, role):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            return self.headers[section]
        return None


    def setData(self, index, value, role):
        if not index.isValid():
            return False

        row = index.row()
        col = index.column()

        if self.current_op_idx < 0:
            return False

        if col == 1:
            new_val = int(value)
            self._data[row][col] = new_val
            self.pipeline.setExtrudeSubsetParam(self.current_op_idx, row,
                                                'layers_number', new_val)
        elif col == 2:
            new_val = from_qvariant(value, float)
            self._data[row][col] = new_val
            self.pipeline.setExtrudeSubsetParam(self.current_op_idx, row,
                                                'thickness', new_val)
        elif col == 3:
            new_val = from_qvariant(value, float)
            self._data[row][col] = new_val
            self.pipeline.setExtrudeSubsetParam(self.current_op_idx, row,
                                                'reason', new_val)
        elif col == 4:
            new_val = str(value)
            self._data[row][col] = new_val
            self.pipeline.setExtrudeSubsetParam(self.current_op_idx, row,
                                                'selector', new_val)

        self.dataChanged.emit(index, index)
        return True


    def getData(self, index):
        row = index.row()
        return self._data[row]


    def newItem(self, existing_tw=None):
        """
        Add a new subset to the current extrusion operation.
        """
        if self.current_op_idx < 0:
            return

        s = self.pipeline.addExtrudeSubset(self.current_op_idx)
        if s is not None:
            name = str(s.get('name', len(self._data) + 1))
            nlayer = s.get('layers_number', 2)
            thick = s.get('thickness', 1.0)
            reason = s.get('reason', 1.5)
            support = s.get('selector', 'all[]')
            self._data.append([name, nlayer, thick, reason, support])
            self.setRowCount(len(self._data))


    def deleteItem(self, row):
        """
        Delete a subset from the current extrusion operation.
        """
        if self.current_op_idx < 0 or row < 0 or row >= len(self._data):
            return

        del self._data[row]
        self.pipeline.deleteExtrudeSubset(self.current_op_idx, row)
        for i, r in enumerate(self._data):
            r[0] = str(i + 1)
        self.setRowCount(len(self._data))


#-------------------------------------------------------------------------------
# StandardItemModelThinWall class
#-------------------------------------------------------------------------------

class StandardItemModelThinWall(QStandardItemModel):

    def __init__(self, parent, mdl):
        """
        """
        QStandardItemModel.__init__(self)

        self.headers = [ self.tr("zone id"),
                         self.tr("selector")]

        self.setColumnCount(len(self.headers))
        self.parent_widget = parent

        self.tooltip = []

        self._data  = []
        self.mdl    = mdl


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
            return Qt.ItemFlag.ItemIsSelectable
        else:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEditable


    def headerData(self, section, orientation, role):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            return self.headers[section]
        return None


    def setData(self, index, value, role):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled

        # Update the row in the table
        row = index.row()
        col = index.column()
        name = row

        if col == 1:
            new_sup = str(value)
            self._data[row][col] = new_sup
            self.mdl.replaceThinWall(name, new_sup)
            self.dataChanged.emit(index, index)

        return True


    def getData(self, index):
        row = index.row()
        return self._data[row]


    def newItem(self, existing_tw=None):
        """
        Add/load a scalar in the model.
        """
        row = self.rowCount()

        name = ""
        if existing_tw is None :
            self.mdl.addThinWall()
            name = row
        else:
            name = existing_tw

        support = self.mdl.getThinWall(name)

        thin = [str(name), support]

        self._data.append(thin)
        self.setRowCount(row + 1)


    def deleteItem(self, row):
        """
        Delete the row in the model.
        """
        del self._data[row]
        self.mdl.deleteThinWall(row)
        row = self.rowCount()
        self.setRowCount(row - 1)


#-------------------------------------------------------------------------------
# Combo box delegate for the name of the operation.
#-------------------------------------------------------------------------------

class OpNameDelegate(QItemDelegate):
    """
    Use of a QLineEdit in the table.
    """
    def __init__(self, parent=None):
        QItemDelegate.__init__(self, parent)
        self.parent_widget = parent
        self.old_plabel = ""


    def createEditor(self, parent, option, index):
        editor = QLineEdit(parent)
        self.old_label = ""
        rx = "[_a-zA-Z][_A-Za-z0-9]{1," + str(LABEL_LENGTH_MAX-1) + "}"
        self.regExp = QRegularExpression(rx)
        v = RegExpValidator(editor, self.regExp)
        editor.setValidator(v)
        return editor


    def setEditorData(self, editor, index):
        editor.setAutoFillBackground(True)
        value = index.model().data(index, Qt.ItemDataRole.DisplayRole)
        self.old_plabel = str(value)
        editor.setText(value)


    def setModelData(self, editor, model, index):
        if not editor.isModified():
            return

        if editor.validator().state == QValidator.State.Acceptable:
            new_plabel = str(editor.text())
            if new_plabel == self.old_plabel:
                return

            for op in model.mdl.getOperations():
                try:
                    op_name = op['name']
                except Exception:
                    continue
                if op_name == new_plabel:
                    QMessageBox.warning(self.parent_widget,
                                        self.tr("Warning"),
                                        "Name '" + op_name + "' is already in use by another operation.")
                    new_plabel = self.old_plabel

            model.setData(index, new_plabel, Qt.ItemDataRole.DisplayRole)


#-------------------------------------------------------------------------------
# Model class
#-------------------------------------------------------------------------------

class StandardItemModelPrepro(QStandardItemModel):

    def __init__(self, parent, mdl=None):
        """
        """
        QStandardItemModel.__init__(self)

        self.parent_widget = parent
        self.mdl = mdl
        self.opDescr = PreproPipelineModel().getOpDescr()

        self.headers = [self.tr("Name"),
                        self.tr("Operation"),
                        self.tr("Verbosity"),
                        self.tr("Visualization"),
                        self.tr("Remarks")]

        self.tooltip = [self.tr("Operation name"),
                        self.tr("Type of preprocessing operation"),
                        self.tr("Verbosity level"),
                        self.tr("Visualization output level (0 for none)"),
                        self.tr("Optional description or remarks")]

        self.setColumnCount(len(self.headers))

        self.data_prepro = []
        if mdl:
            self.populateModel()


    def populateModel(self):
        for j in range(self.mdl.getOpCount()):
            d = self.mdl.getOp(j)
            self.data_prepro.append(d)
            row = self.rowCount()
            self.setRowCount(row+1)


    def data(self, index, role):
        if not index.isValid():
            return None
        row = index.row()
        col = index.column()

        if role == Qt.ItemDataRole.ToolTipRole:
            return self.tooltip[col]

        elif role == Qt.ItemDataRole.DisplayRole:
            if col == 0:
                return self.data_prepro[row]['name']
            elif col == 1:
                op_type = self.data_prepro[row]['op_type']
                return self.opDescr[op_type]
            elif col == 2:
                return self.data_prepro[row]['verbosity']
            elif col == 3:
                return self.data_prepro[row]['visualization']
            elif col == 4:
                return self.data_prepro[row]['notes']

        elif role == Qt.ItemDataRole.BackgroundRole:
            if col == 1:
                return QBrush(QColor(240, 240, 240))

        return None


    def flags(self, index):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled
        col = index.column()

        if col == 1:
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
            k = 'name'
        elif col == 1:
            return False
        elif col == 2:
            k = 'verbosity'
        elif col == 3:
            k = 'visualization'
        elif col == 4:
            k = 'notes'

        self.data_prepro[row][k] = str(value)
        self.mdl.modifyOp(row, k, self.data_prepro[row])

        log.debug("setData -> data_prepro = %s" % self.data_prepro)
        self.dataChanged.emit(index, index)
        return True


    def addItem(self, op_type=None):
        """
        Add an item in the QTableView.
        """
        title = self.tr("Warning")

        op = self.mdl.addOp(op_type=op_type)

        self.data_prepro.append(op)
        log.debug("addItem -> data_prepro = %s" % self.data_prepro)
        row = self.rowCount()
        self.setRowCount(row+1)


    def delItem(self, row):
        """
        Delete an item from the QTableView.
        """
        log.debug("StandardItemModelPrepro.delete row = %i %i" % (row, self.mdl.getOpCount()))

        self.mdl.deleteOp(row)
        del self.data_prepro[row]
        row = self.rowCount()
        self.setRowCount(row-1)


    def moveItem(self, row, new_row):
        """
        Move an item from row to new_row in data_prepro and model.
        """
        if not (0 <= row < len(self.data_prepro) and
                0 <= new_row < len(self.data_prepro)):
            return False

        self.layoutAboutToBeChanged.emit()
        item = self.data_prepro.pop(row)
        self.data_prepro.insert(new_row, item)

        if hasattr(self.mdl, 'moveOp'):
            self.mdl.moveOp(row, new_row)

        self.layoutChanged.emit()
        return True

#-------------------------------------------------------------------------------
# Main class
#-------------------------------------------------------------------------------

class PreprocessingView(QWidget, Ui_PreprocessingForm):
    """
    """
    def _getOpParam(self, key, default=0.0):
        """
        Return the value of key for the current preprocessing operation.
        """
        if self.current_op_idx >= 0:
            op = self.modelPipeline.getOp(self.current_op_idx)
            if op is not None:
                return op.get(key, default)
        return default


    def _setOpParam(self, key, value):
        """
        Set the value of key for the current preprocessing operation.
        """
        if self.current_op_idx >= 0 and not self._updating_view:
            self.modelPipeline.modifyOp(self.current_op_idx, key, value)


    def __init__(self, parent, case, stbar):
        """
        Constructor
        """
        QWidget.__init__(self, parent)
        Ui_PreprocessingForm.__init__(self)
        self.setupUi(self)

        # Units shown next to the values
        for field, unit in ((self.lineEditAngle, '°'),
                            (self.lineEditX1, 'm'),
                            (self.lineEditY1, 'm'),
                            (self.lineEditZ1, 'm'),
                            (self.lineEditTX, 'm'),
                            (self.lineEditTY, 'm'),
                            (self.lineEditTZ, 'm'),
                            (self.lineEditMeshSmoothe, '°'),
                            (self.lineEditWarp, '°')):
            field.setUnit(unit)

        self.stbar = stbar
        self.case = case
        self.case.undoStopGlobal()
        self.mdl = SolutionDomainModel(self.case)

        # Preprocessing operation pipeline

        self.modelPipeline = PreproPipelineModel(self.case)
        self.tableModel = StandardItemModelPrepro(self, self.modelPipeline)

        self.tableView.setModel(self.tableModel)
        self.op_descr = PreproPipelineModel().getOpDescr()
        self.add_op_menu = QMenu(self)
        for k in self.op_descr:
            l = self.op_descr[k]
            self.add_op_menu.addAction(str(l), lambda key=k: self.slotAddOp(key))

        self.pushButtonAdd.setMenu(self.add_op_menu)

        # Connections
        self.pushButtonDelete.clicked.connect(self.slotDeleteOp)
        self.pushButtonUp.clicked.connect(self.slotOpUp)
        self.pushButtonDown.clicked.connect(self.slotOpDown)

        op_name_delegate = OpNameDelegate(self.tableView)

        self.tableView.setItemDelegateForColumn(0, op_name_delegate)
        self._tableViewLayout()

        self.current_op_idx = -1
        self._updating_view = False
        self.perio_mode = "translation"

        # Initially hide main widget group boxes
        self.updateOpView(-1)

        # 2) Mesh preprocessing layout

        # 2.2) Connections

        self.lineEditSelection.textChanged[str].connect(self.slotSelection)
        self.lineEditFraction.textChanged[str].connect(self.slotFraction)
        self.lineEditPlane.textChanged[str].connect(self.slotPlane)

        notebook = NotebookModel(self.case)

        # 2.3) Value fields
        self.lineEditWarp.configure('real', min=0.0)
        self.lineEditWarp.setNotebookModel(notebook)
        self.lineEditWarp.bind(lambda: self._getOpParam('angle', 0.01),
                               lambda v: self._setOpParam('angle', v))

        self.lineEditMeshSmoothe.configure('real', min=0.0, max=90.0)
        self.lineEditMeshSmoothe.setNotebookModel(notebook)
        self.lineEditMeshSmoothe.bind(lambda: self._getOpParam('smooth_angle', 25.0),
                                      lambda v: self._setOpParam('smooth_angle', v))

        validatorFraction = DoubleValidator(self.lineEditFraction, min=0.0, max=0.49)
        self.lineEditFraction.setValidator(validatorFraction)
        validatorPlane = DoubleValidator(self.lineEditPlane, min=0.0, max=180.0)
        self.lineEditPlane.setValidator(validatorPlane)

        # 2.4) Faces to join selection (Custom Widgets)

        # 2.5) Thin wall

        # delegateLabel   = MeshNumberDelegate(self.tableViewThinWall)
        # delegateSupport = LineEditDelegateSelector(self.tableViewThinWall)

        # self.tableViewThinWall.setItemDelegateForColumn(0, delegateLabel)
        # self.tableViewThinWall.setItemDelegateForColumn(1, delegateSupport)

        # load values
        # for tw in range(self.mdl.getThinWallSelectionsCount()):
        #    self.tableModelThinWall.newItem(tw)

        # 2.5) Extrude

        self.tableModelExtrude = StandardItemModelExtrude(self, self.modelPipeline)
        self.tableViewExtrude.setModel(self.tableModelExtrude)
        self.tableViewExtrude.horizontalHeader().setSectionResizeMode(4,QHeaderView.ResizeMode.Stretch)
        self.tableViewExtrude.resizeColumnsToContents()
        self.tableViewExtrude.resizeRowsToContents()
        self.tableViewExtrude.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.tableViewExtrude.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)

        delegateLabel   = MeshNumberDelegate(self.tableViewExtrude)
        delegateLayer   = IntDelegate(self.tableViewExtrude)
        delegateSupport = LineEditDelegateSelector(self.tableViewExtrude)
        delegateFloat = FloatDelegate(self.tableViewExtrude)

        self.tableViewExtrude.setItemDelegateForColumn(0, delegateLabel)   # Id
        self.tableViewExtrude.setItemDelegateForColumn(1, delegateLayer)   # nlayers
        self.tableViewExtrude.setItemDelegateForColumn(2, delegateFloat)   # thickness
        self.tableViewExtrude.setItemDelegateForColumn(3, delegateFloat)   # reason
        self.tableViewExtrude.setItemDelegateForColumn(4, delegateSupport) # criteria

        # Connections
        self.pushButtonAddExtrude.clicked.connect(self.slotAddExtrude)
        self.pushButtonDeleteExtrude.clicked.connect(self.slotDeleteExtrude)

        # 3) Periodicities

        # self.perio_mode = ""

        # Model for periodicities

        # model = StandardItemModelFaces(self, self.mdl, 'face_periodicity')

        # Combo model for type of periodicity
        self.modelComboPeriod = ComboModel(self.comboBoxPeriodicity, 3, 1)
        self.modelComboPeriod.addItem(self.tr("Periodicity by translation"), "translation")
        self.modelComboPeriod.addItem(self.tr("Periodicity by rotation (defined by angle and direction)"), "rotation")
        self.modelComboPeriod.addItem(self.tr("Composite periodicity (defined by matrix)"), "mixed")

        # Display
        self.groupBoxTranslation.hide()
        self.groupBoxRotation.hide()
        self.groupBoxMixed.hide()

        # Periodicity values
        period_bindings = [
            (self.lineEditTX, 'translation_x', 0.0),
            (self.lineEditTY, 'translation_y', 0.0),
            (self.lineEditTZ, 'translation_z', 0.0),
            (self.lineEditAngle, 'rotation_angle', 0.0),
            (self.lineEditDX, 'rotation_dx', 0.0),
            (self.lineEditDY, 'rotation_dy', 0.0),
            (self.lineEditDZ, 'rotation_dz', 1.0),
            (self.lineEditX1, 'rotation_x1', 0.0),
            (self.lineEditY1, 'rotation_y1', 0.0),
            (self.lineEditZ1, 'rotation_z1', 0.0),
        ] + [
            (getattr(self, f'lineEditM{r}{c}'), f'matrix_m{r}{c}', 1.0 if (r == c and r <= 3) else 0.0)
            for r in (1, 2, 3) for c in (1, 2, 3, 4)
        ]

        for entry, tag, default_val in period_bindings:
            if tag == 'rotation_angle':
                entry.configure('real', min=0.0)
            else:
                entry.configure('real')
            entry.setNotebookModel(notebook)
            entry.bind(lambda t=tag, d=default_val: self._getOpParam(t, d),
                       lambda v, t=tag: self._setOpParam(t, v))

        # Connections

        selectionModel = self.tableView.selectionModel()
        selectionModel.selectionChanged.connect(self.slotUpdateOpView)

        # self.widgetFacesPerio.pushButtonDelete.clicked.connect(self.slotDeletePeriodicity)

        self.comboBoxPeriodicity.activated[int].connect(self.slotPeriodicityMode)

        # self.tabWidget.currentChanged[int].connect(self.slotchanged)

        # Initial operation selection
        if self.tableModel.rowCount() > 0:
            index = self.tableModel.index(0, 0)
            self.tableView.setCurrentIndex(index)
            self.updateOpView(0)
        else:
            self.updateOpView(-1)

    def _tableViewLayout(self):
        """
        Configure QTableView column layout so the last column stretches.
        """
        header = self.tableView.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        last_col = self.tableModel.columnCount() - 1
        if last_col >= 0:
            header.setSectionResizeMode(last_col,
                                        QHeaderView.ResizeMode.Stretch)
        header.setStretchLastSection(True)


    @Slot(str)
    def slotAddOp(self, text):
        """
        Add a preprocessing option and call PreproOpDelegate editor.
        """
        self.tableView.clearSelection()
        self.tableModel.addItem(op_type=text)

        row = self.tableModel.rowCount() - 1
        if row >= 0:
            index = self.tableModel.index(row, 0)
            self.tableView.setCurrentIndex(index)
            self.tableView.scrollTo(index)
            # self.tableView.edit(index)

        self._tableViewLayout()
        self.updateOpView(row)


    @Slot(bool)
    def slotDeleteOp(self):
        """
        Delete a preprocessing option (one by one).
        """
        row = self.tableView.currentIndex().row()
        last_row = self.tableModel.rowCount() - 1
        if row >= 0 :
            log.debug("slotDeleteOp -> %s" % row)
            self.tableModel.delItem(row)
            self._tableViewLayout()
            if row >= last_row:
                row -= 1
                index = self.tableModel.index(row, 0)
                self.tableView.setCurrentIndex(index)
                if row >= 0:
                    self.tableView.scrollTo(index)

        self.updateOpView(row)


    def moveRow(self, row, new_row):
        """
        Move a single selected row.
        """
        if self.tableModel.moveItem(row, new_row):
            new_index = self.tableModel.index(new_row, 0)
            self.tableView.setCurrentIndex(new_index)
            self.tableView.selectRow(new_row)
            return True
        return False


    @Slot(bool)
    def slotOpUp(self):
        """
        Move a single selected row upwards.
        """
        index = self.tableView.currentIndex()
        if not index.isValid():
            return False

        row = index.row()
        if row <= 0:
            return False

        return self.moveRow(row, row - 1)


    @Slot(bool)
    def slotOpDown(self):
        """
        Move a single selected row downwards.
        """
        index = self.tableView.currentIndex()
        if not index.isValid():
            return False

        row = index.row()
        if row < 0 or row >= self.tableModel.rowCount() - 1:
            return False

        return self.moveRow(row, row + 1)


    def updateOpView(self, idx):
        """
        Update the display for the operation with index (row) idx.
        """
        log.debug("updateOpView idx = %i " % idx)

        self.current_op_idx = idx

        self.groupBoxSelection.hide()
        self.groupBoxPerio.hide()
        self.groupBoxJoin.hide()
        self.groupBoxMeshExtrude.hide()
        self.groupBoxMeshSmoothe.hide()
        self.groupBoxWarp.hide()
        self.groupBoxTranslation.hide()
        self.groupBoxRotation.hide()
        self.groupBoxMixed.hide()

        enable_delete = False
        enable_up = False
        enable_down = False

        if idx >= 0:
            enable_delete = True
            if idx > 0:
                enable_up = True
            if idx < self.tableView.model().rowCount() - 1:
                enable_down = True

        self.pushButtonDelete.setEnabled(enable_delete)
        self.pushButtonUp.setEnabled(enable_up)
        self.pushButtonDown.setEnabled(enable_down)

        if idx < 0:
            self.tableView.selectionModel().clearCurrentIndex()
            return

        op = self.modelPipeline.getOp(idx)
        if op is None:
            return

        op_type = op.get('op_type', 'user_defined')

        self._updating_view = True
        try:
            if op_type == 'subdivide_warped':
                self.groupBoxWarp.show()
                self.frameWarp.show()
                self.lineEditWarp.refresh()

            elif op_type == 'smoothe':
                self.groupBoxMeshSmoothe.show()
                self.frameSmooth.show()
                self.lineEditMeshSmoothe.refresh()

            elif op_type == 'face_joining':
                self.groupBoxSelection.show()
                self.groupBoxJoin.show()
                self.lineEditSelection.setText(str(op.get('selector', 'all[]')))
                self.lineEditFraction.setText(str(op.get('fraction', 0.1)))
                self.lineEditPlane.setText(str(op.get('plane', 25.0)))

            elif op_type == 'periodicity':
                self.groupBoxSelection.show()
                self.groupBoxJoin.show()
                self.groupBoxPerio.show()
                self.lineEditSelection.setText(str(op.get('selector', 'all[]')))
                self.lineEditFraction.setText(str(op.get('fraction', 0.1)))
                self.lineEditPlane.setText(str(op.get('plane', 25.0)))

                perio_mode = op.get('mode', 'translation')
                self.perio_mode = perio_mode
                self.modelComboPeriod.setItem(str_model=perio_mode)

                if perio_mode == 'translation':
                    self.groupBoxTranslation.show()
                    self.lineEditTX.refresh()
                    self.lineEditTY.refresh()
                    self.lineEditTZ.refresh()

                elif perio_mode == 'rotation':
                    self.groupBoxRotation.show()
                    for entry in (self.lineEditAngle,
                                  self.lineEditDX, self.lineEditDY, self.lineEditDZ,
                                  self.lineEditX1, self.lineEditY1, self.lineEditZ1):
                        entry.refresh()

                elif perio_mode == 'mixed':
                    self.groupBoxMixed.show()
                    for r in (1, 2, 3):
                        for c in (1, 2, 3, 4):
                            getattr(self, f'lineEditM{r}{c}').refresh()

            elif op_type in ('extrude', 'boundary_layer'):
                self.groupBoxMeshExtrude.show()
                if op_type == 'boundary_layer':
                    self.groupBoxMeshExtrude.setTitle(
                        self.tr("Boundary layer extrusion"))
                else:
                    self.groupBoxMeshExtrude.setTitle(
                        self.tr("Mesh extrusion"))
                self.tableModelExtrude.loadOperation(idx)

            elif op_type in ('boundary_insert', 'remove_cells', 'refine'):
                self.groupBoxSelection.show()
                self.lineEditSelection.setText(str(op.get('selector', 'all[]')))
        finally:
            self._updating_view = False


    @Slot("QItemSelection", "QItemSelection")
    def slotUpdateOpView(self, selection, deselection):
        """
        This slot updates the display for the operation selected
        in the table view.
        """
        indexes = selection.indexes()
        if indexes:
            idx = indexes[0].row()
        else:
            idx = self.tableView.currentIndex().row()
        log.debug("slotUpdateOpView idx = %i " % idx)
        self.updateOpView(idx)


    @Slot(str)
    def slotSelection(self, text):
        """
        Criteria / selector string for current operation.
        """
        if self._updating_view or self.current_op_idx < 0:
            return
        self.modelPipeline.modifyOp(self.current_op_idx, 'selector', str(text))


    @Slot(str)
    def slotFraction(self, text):
        """
        Fraction tolerance for current operation.
        """
        if self._updating_view or self.current_op_idx < 0:
            return
        if self.lineEditFraction.validator().state == QValidator.State.Acceptable:
            val = float(text)
            self.modelPipeline.modifyOp(self.current_op_idx, 'fraction', val)


    @Slot(str)
    def slotPlane(self, text):
        """
        Plane tolerance for current operation.
        """
        if self._updating_view or self.current_op_idx < 0:
            return
        if self.lineEditPlane.validator().state == QValidator.State.Acceptable:
            val = float(text)
            self.modelPipeline.modifyOp(self.current_op_idx, 'plane', val)


    @Slot(int)
    def slotPeriodicityMode(self, idx):
        """
        Periodicity mode changed for current operation.
        """
        if self._updating_view or self.current_op_idx < 0:
            return

        text = self.comboBoxPeriodicity.currentText()
        perio_mode = self.modelComboPeriod.dicoV2M.get(str(text), "translation")
        self.perio_mode = perio_mode
        self.modelPipeline.modifyOp(self.current_op_idx, 'mode', perio_mode)

        self.groupBoxTranslation.hide()
        self.groupBoxRotation.hide()
        self.groupBoxMixed.hide()

        if perio_mode == "translation":
            self.groupBoxTranslation.show()
            self.lineEditTX.refresh()
            self.lineEditTY.refresh()
            self.lineEditTZ.refresh()
        elif perio_mode == "rotation":
            self.groupBoxRotation.show()
            for entry in (self.lineEditAngle,
                          self.lineEditDX, self.lineEditDY, self.lineEditDZ,
                          self.lineEditX1, self.lineEditY1, self.lineEditZ1):
                entry.refresh()
        elif perio_mode == "mixed":
            self.groupBoxMixed.show()
            for r in (1, 2, 3):
                for c in (1, 2, 3, 4):
                    getattr(self, f'lineEditM{r}{c}').refresh()


    @Slot()
    def slotAddExtrude(self):
        """
        Add a mesh extrusion.
        """
        self.tableViewExtrude.clearSelection()
        self.tableModelExtrude.newItem()
        self.tableViewExtrude.resizeColumnsToContents()
        self.tableViewExtrude.resizeRowsToContents()


    @Slot()
    def slotDeleteExtrude(self):
        """
        Delete a mesh extrusion from the list.
        """
        row = self.tableViewExtrude.currentIndex().row()
        if row >= 0 :
            log.debug("slotDeleteExtrude -> %s" % row)
            self.tableModelExtrude.deleteItem(row)


#-------------------------------------------------------------------------------
# Testing part
#-------------------------------------------------------------------------------


if __name__ == "__main__":
    pass


#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

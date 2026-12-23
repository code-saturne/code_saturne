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
    def __init__(self, parent=None, exclusive_min=True):
        super(IntDelegate, self).__init__(parent)
        self.exclusive_min = exclusive_min


    def createEditor(self, parent, option, index):
        editor = QLineEdit(parent)
        validator = IntValidator(editor, min=0)
        validator.setExclusiveMin(self.exclusive_min)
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
# Model class (list of operations, shown by the pipeline view)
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

        if k in ('verbosity', 'visualization'):
            value = int(value)
        else:
            value = str(value)

        # Pass only the new value: the model needs the old name to
        # update the source of the next operation when renaming.
        self.mdl.modifyOp(row, k, {k: value})
        self.data_prepro[row][k] = value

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
# Pipeline view: one block per operation, from the input mesh to the
# computational mesh
#-------------------------------------------------------------------------------

_PIPELINE_MIME = "application/x-code-saturne-prepro-op"


def _opIcon(op_type):
    """
    Return the icon of a preprocessing operation type, or an empty icon.
    """
    icon = QIcon()
    if op_type:
        name = 'prepro-' + str(op_type).replace('_', '-')
        for size in (22, 32):
            path = ':/data/icons/%dx%d/%s.png' % (size, size, name)
            if QFile.exists(path):
                icon.addFile(path, QSize(size, size))
    return icon


def _blendColor(c1, c2, t):
    """
    Return the color c1 * (1 - t) + c2 * t.
    """
    return QColor(int(c1.red()*(1-t) + c2.red()*t),
                  int(c1.green()*(1-t) + c2.green()*t),
                  int(c1.blue()*(1-t) + c2.blue()*t))


class PipelineBlock(QWidget):
    """
    Block representing one step of the preprocessing pipeline.
    """
    if QT_API == "PYSIDE6":
        clicked = Signal(int)
        doubleClicked = Signal(int)
        contextMenuRequested = Signal(int, QPoint)
    else:
        clicked = pyqtSignal(int)
        doubleClicked = pyqtSignal(int)
        contextMenuRequested = pyqtSignal(int, QPoint)

    def __init__(self, parent, row, title, name, details="", terminal=False,
                 icon=None):
        QWidget.__init__(self, parent)
        self.row = row
        self.terminal = terminal
        self.selected = False
        self._press_pos = None

        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 8, 10, 8)
        layout.setSpacing(2)

        self.labelIcon = QLabel(self)
        self.labelIcon.setFixedSize(22, 22)
        self.labelTitle = QLabel(self)
        self.labelName = QLabel(self)
        font = self.labelName.font()
        font.setBold(True)
        self.labelName.setFont(font)
        self.labelDetails = QLabel(self)

        if terminal:
            # Input and output: title above the name
            self.labelIcon.hide()
            layout.addWidget(self.labelTitle)
            layout.addWidget(self.labelName)
            self.setFixedWidth(150)
        else:
            # Operation: icon and name; type and levels in the tooltip
            name_layout = QHBoxLayout()
            name_layout.setContentsMargins(0, 0, 0, 0)
            name_layout.setSpacing(6)
            name_layout.addWidget(self.labelIcon)
            name_layout.addWidget(self.labelName, 1)
            layout.addLayout(name_layout)
            self.labelTitle.hide()
            self.setFixedWidth(140)
        self.labelDetails.hide()

        self.setTexts(title, name, details)
        self.setIcon(icon)

        if not terminal:
            self.setCursor(Qt.CursorShape.PointingHandCursor)


    def setTexts(self, title, name, details=""):
        self.labelTitle.setText(title)
        self.labelName.setText(name)
        self.labelDetails.setText(details)


    def setIcon(self, icon):
        if self.terminal:
            return
        if icon is None or icon.isNull():
            self.labelIcon.hide()
        else:
            self.labelIcon.setPixmap(icon.pixmap(22, 22))
            self.labelIcon.show()


    def setSelected(self, selected):
        if self.selected != selected:
            self.selected = selected
            self.update()


    def paintEvent(self, event):
        window = self.palette().color(QPalette.ColorRole.Window)
        text = self.palette().color(QPalette.ColorRole.WindowText)
        highlight = self.palette().color(QPalette.ColorRole.Highlight)

        if self.terminal:
            fill = window
        elif window.lightness() > 128:
            fill = window.lighter(108)
        else:
            fill = window.lighter(130)
        if self.selected:
            fill = _blendColor(fill, highlight, 0.15)
            pen = QPen(highlight, 2)
        else:
            pen = QPen(_blendColor(window, text, 0.35), 1)
        if self.terminal:
            pen.setStyle(Qt.PenStyle.DashLine)

        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setPen(pen)
        painter.setBrush(fill)
        painter.drawRoundedRect(QRectF(self.rect()).adjusted(1, 1, -1, -1), 6, 6)
        painter.end()


    def mousePressEvent(self, event):
        if not self.terminal and event.button() == Qt.MouseButton.LeftButton:
            self._press_pos = event.pos()
            self.clicked.emit(self.row)
        QWidget.mousePressEvent(self, event)


    def mouseMoveEvent(self, event):
        if self.terminal or self._press_pos is None:
            return
        if not (event.buttons() & Qt.MouseButton.LeftButton):
            return
        if (event.pos() - self._press_pos).manhattanLength() \
           < QApplication.startDragDistance():
            return
        self._press_pos = None
        mime = QMimeData()
        mime.setData(_PIPELINE_MIME, QByteArray(str(self.row).encode()))
        drag = QDrag(self)
        drag.setMimeData(mime)
        drag.setPixmap(self.grab())
        drag.setHotSpot(event.pos())
        drag.exec(Qt.DropAction.MoveAction)


    def mouseReleaseEvent(self, event):
        self._press_pos = None
        QWidget.mouseReleaseEvent(self, event)


    def mouseDoubleClickEvent(self, event):
        if not self.terminal:
            self.doubleClicked.emit(self.row)


    def contextMenuEvent(self, event):
        if not self.terminal:
            self.contextMenuRequested.emit(self.row, event.globalPos())


class PipelineLink(QWidget):
    """
    Arrow between two blocks, with a button to insert an operation there.
    """
    def __init__(self, parent, menu, tooltip):
        QWidget.__init__(self, parent)
        self.setFixedWidth(44)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.button = QToolButton(self)
        self.button.setText("+")
        self.button.setToolTip(tooltip)
        self.button.setFixedSize(22, 22)
        self.button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.button.setStyleSheet("QToolButton::menu-indicator { image: none; }")
        self.button.setMenu(menu)
        layout.addWidget(self.button, 0, Qt.AlignmentFlag.AlignCenter)


    def paintEvent(self, event):
        window = self.palette().color(QPalette.ColorRole.Window)
        text = self.palette().color(QPalette.ColorRole.WindowText)
        color = _blendColor(window, text, 0.45)

        y = self.height() / 2.
        x1 = self.width() - 2.
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setPen(QPen(color, 1.5))
        painter.drawLine(QPointF(0, y), QPointF(x1, y))
        painter.setBrush(color)
        painter.drawPolygon(QPolygonF([QPointF(x1, y),
                                       QPointF(x1 - 6, y - 4),
                                       QPointF(x1 - 6, y + 4)]))
        painter.end()


class PipelineContainer(QWidget):
    """
    Row of blocks, accepting blocks dropped to reorder operations.
    """
    def __init__(self, pipeline_view):
        QWidget.__init__(self)
        self.pipelineView = pipeline_view
        self.setAcceptDrops(True)
        self._drop_x = None


    def _dropSlot(self, x):
        """
        Return the insertion slot (0 to number of operations) for
        position x, and the x coordinate of the indicator.
        """
        blocks = self.pipelineView.blocks
        slot = 0
        for b in blocks:
            if x > b.geometry().center().x():
                slot += 1
        if slot < len(blocks):
            xi = blocks[slot].geometry().left() - 4
        elif blocks:
            xi = blocks[-1].geometry().right() + 4
        else:
            xi = x
        return slot, xi


    def dragEnterEvent(self, event):
        if event.mimeData().hasFormat(_PIPELINE_MIME):
            event.acceptProposedAction()


    def dragMoveEvent(self, event):
        if event.mimeData().hasFormat(_PIPELINE_MIME):
            pos = event.position().toPoint() if hasattr(event, 'position') \
                else event.pos()
            self._drop_x = self._dropSlot(pos.x())[1]
            self.update()
            event.acceptProposedAction()


    def dragLeaveEvent(self, event):
        self._drop_x = None
        self.update()


    def dropEvent(self, event):
        self._drop_x = None
        self.update()
        if not event.mimeData().hasFormat(_PIPELINE_MIME):
            return
        row = int(bytes(event.mimeData().data(_PIPELINE_MIME)).decode())
        pos = event.position().toPoint() if hasattr(event, 'position') \
            else event.pos()
        slot = self._dropSlot(pos.x())[0]
        new_row = slot - 1 if slot > row else slot
        event.acceptProposedAction()
        if new_row != row:
            self.pipelineView.view.moveRow(row, new_row)


    def paintEvent(self, event):
        QWidget.paintEvent(self, event)
        if self._drop_x is not None:
            painter = QPainter(self)
            color = self.palette().color(QPalette.ColorRole.Highlight)
            painter.setPen(QPen(color, 3))
            painter.drawLine(QPointF(self._drop_x, 4),
                             QPointF(self._drop_x, self.height() - 4))
            painter.end()


class PreproPipelineView(QWidget):
    """
    Horizontal view of the preprocessing pipeline.
    """
    def __init__(self, parent, view):
        QWidget.__init__(self, parent)
        self.view = view
        self.blocks = []
        self.current = -1
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)

        self.scrollArea = QScrollArea(self)
        self.scrollArea.setWidgetResizable(True)
        self.scrollArea.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.scrollArea.setFrameShape(QFrame.Shape.NoFrame)
        layout.addWidget(self.scrollArea)

        self.labelStatus = QLabel(self)
        self.labelStatus.setWordWrap(True)
        layout.addWidget(self.labelStatus)

        model = view.tableModel
        model.rowsInserted.connect(self.refresh)
        model.rowsRemoved.connect(self.refresh)
        model.layoutChanged.connect(self.refresh)
        model.dataChanged.connect(self.refresh)
        model.modelReset.connect(self.refresh)

        self.refresh()


    def _insertMenu(self, position):
        """
        Menu of operation types to insert at a given position.
        """
        menu = QMenu(self)
        op_descr = self.view.op_descr
        for k in op_descr:
            menu.addAction(_opIcon(k), str(op_descr[k]),
                           lambda key=k, pos=position: self.view.insertOp(pos, key))
        return menu


    def _blockTexts(self, op):
        title = str(self.view.op_descr.get(op.get('op_type'),
                                           op.get('op_type', '')))
        details = self.tr("verbosity %s, visu. %s") \
            % (op.get('verbosity', ''), op.get('visualization', ''))
        return title, str(op.get('name', '')), details


    def _blockToolTip(self, op):
        title = self._blockTexts(op)[0]
        tip = title + "\n" + self.tr("Source: %s") % (op.get('source') or 'input')
        tip += "\n" + self.tr("Verbosity %s, visualization %s") \
            % (op.get('verbosity', ''), op.get('visualization', ''))
        if op.get('notes'):
            tip += "\n" + str(op.get('notes'))
        return tip


    def refresh(self, *args):
        """
        Update the blocks from the operations list.
        """
        ops = self.view.tableModel.data_prepro

        if self.scrollArea.widget() is not None and len(ops) == len(self.blocks):
            for block, op in zip(self.blocks, ops):
                block.setTexts(*self._blockTexts(op))
                block.setIcon(_opIcon(op.get('op_type')))
                block.setToolTip(self._blockToolTip(op))
        else:
            self._rebuild(ops)

        self.setCurrent(self.current)
        self._updateStatus(ops)


    def _rebuild(self, ops):
        container = PipelineContainer(self)
        hbox = QHBoxLayout(container)
        hbox.setContentsMargins(4, 4, 4, 4)
        hbox.setSpacing(0)

        hbox.addWidget(PipelineBlock(container, -1, self.tr("Input"),
                                     self.tr("Mesh files"), terminal=True))
        self.blocks = []
        for i, op in enumerate(ops):
            hbox.addWidget(PipelineLink(container, self._insertMenu(i),
                                        self.tr("Insert an operation here")))
            block = PipelineBlock(container, i, *self._blockTexts(op),
                                  icon=_opIcon(op.get('op_type')))
            block.setToolTip(self._blockToolTip(op))
            block.clicked.connect(self.slotBlockClicked)
            block.doubleClicked.connect(self.view.editOpName)
            block.contextMenuRequested.connect(self.slotContextMenu)
            hbox.addWidget(block)
            self.blocks.append(block)

        hbox.addWidget(PipelineLink(container, self._insertMenu(len(ops)),
                                    self.tr("Add an operation at the end")))
        hbox.addWidget(PipelineBlock(container, -1, self.tr("Output"),
                                     self.tr("Computational mesh"),
                                     terminal=True))
        hbox.addStretch(1)

        self.scrollArea.setWidget(container)
        h = container.sizeHint().height() \
            + self.scrollArea.horizontalScrollBar().sizeHint().height() + 2
        self.scrollArea.setFixedHeight(h)


    def _updateStatus(self, ops):
        """
        Check that each operation reads the previous one and that
        names are unique.
        """
        errors = []
        names = [op.get('name') for op in ops]
        for i, op in enumerate(ops):
            source = op.get('source') or ''
            if i == 0:
                if source not in ('', 'input'):
                    errors.append(self.tr("'%s' should read the input mesh, not '%s'.")
                                  % (op.get('name'), source))
            elif source != names[i-1]:
                errors.append(self.tr("'%s' reads '%s' instead of '%s'.")
                              % (op.get('name'), source or 'input', names[i-1]))
        for name in sorted(set(n for n in names if names.count(n) > 1)):
            errors.append(self.tr("Name '%s' is used more than once.") % name)

        if errors:
            self.labelStatus.setText(self.tr("Broken pipeline: ") + " ".join(errors))
            self.labelStatus.setStyleSheet("QLabel { color: #c0392b; }")
        else:
            if len(ops) == 0:
                msg = self.tr("No operation: the input mesh is used as it is. "
                              "Use the + button to add an operation.")
            else:
                msg = self.tr("Valid pipeline: %i operation(s). "
                              "Drag a block to change the order.") % len(ops)
            self.labelStatus.setText(msg)
            self.labelStatus.setStyleSheet("")


    def setCurrent(self, row):
        """
        Highlight the block of the operation at the given row.
        """
        self.current = row
        for block in self.blocks:
            block.setSelected(block.row == row)
        if 0 <= row < len(self.blocks):
            self.scrollArea.ensureWidgetVisible(self.blocks[row], 20, 0)


    def slotBlockClicked(self, row):
        self.setFocus()
        self.view.selectOp(row)


    def keyPressEvent(self, event):
        key = event.key()
        n = len(self.blocks)
        if key == Qt.Key.Key_Left and self.current > 0:
            self.view.selectOp(self.current - 1)
        elif key == Qt.Key.Key_Right and self.current < n - 1:
            self.view.selectOp(self.current + 1)
        elif key == Qt.Key.Key_Delete and self.current >= 0:
            self.view.slotDeleteOp()
        else:
            QWidget.keyPressEvent(self, event)


    def slotContextMenu(self, row, pos):
        self.view.selectOp(row)
        n = len(self.blocks)
        menu = QMenu(self)
        menu.addAction(self.tr("Rename"), lambda: self.view.editOpName(row))
        a_left = menu.addAction(self.tr("Move before"), self.view.slotOpUp)
        a_left.setEnabled(row > 0)
        a_right = menu.addAction(self.tr("Move after"), self.view.slotOpDown)
        a_right.setEnabled(row < n - 1)
        menu.addSeparator()
        menu.addAction(self.tr("Delete"), self.view.slotDeleteOp)
        menu.exec(pos)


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

        self.op_descr = PreproPipelineModel().getOpDescr()
        self.current_op_idx = -1
        self._updating_view = False

        self.pipelineView = PreproPipelineView(self.widgetPipeline, self)
        self.widgetPipeline.layout().insertWidget(0, self.pipelineView)
        status = self.pipelineView.labelStatus
        self.pipelineView.layout().removeWidget(status)
        self.horizontalLayoutOpButtons.insertWidget(0, status, 1)

        # Selected operation
        rx = "[_a-zA-Z][_A-Za-z0-9]{0," + str(LABEL_LENGTH_MAX-1) + "}"
        self.lineEditName.setValidator(RegExpValidator(self.lineEditName,
                                                       QRegularExpression(rx)))
        self.lineEditName.editingFinished.connect(self.slotOpName)
        self.spinBoxVerbosity.valueChanged[int].connect(self.slotOpVerbosity)
        self.spinBoxVisualization.valueChanged[int].connect(self.slotOpVisualization)
        self.lineEditNotes.textChanged[str].connect(self.slotOpNotes)
        self.gridLayoutOperation.setColumnStretch(1, 1)

        # Connections
        self.pushButtonDelete.clicked.connect(self.slotDeleteOp)
        self.pushButtonUp.clicked.connect(self.slotOpUp)
        self.pushButtonDown.clicked.connect(self.slotOpDown)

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

        # self.widgetFacesPerio.pushButtonDelete.clicked.connect(self.slotDeletePeriodicity)

        self.comboBoxPeriodicity.activated[int].connect(self.slotPeriodicityMode)

        # self.tabWidget.currentChanged[int].connect(self.slotchanged)

        # Initial operation selection
        if self.tableModel.rowCount() > 0:
            self.updateOpView(0)
        else:
            self.updateOpView(-1)


    @Slot(str)
    def slotAddOp(self, text):
        """
        Add a preprocessing operation at the end of the pipeline.
        """
        self.tableModel.addItem(op_type=text)
        self.updateOpView(self.tableModel.rowCount() - 1)


    def insertOp(self, position, op_type):
        """
        Add an operation of type op_type at the given position.
        """
        self.slotAddOp(op_type)
        last = self.tableModel.rowCount() - 1
        if 0 <= position < last:
            self.moveRow(last, position)


    def selectOp(self, row):
        """
        Select the operation at the given row.
        """
        if 0 <= row < self.tableModel.rowCount():
            self.updateOpView(row)


    def editOpName(self, row):
        """
        Select the operation at the given row and edit its name.
        """
        self.selectOp(row)
        self.lineEditName.setFocus()
        self.lineEditName.selectAll()


    @Slot(bool)
    def slotDeleteOp(self):
        """
        Delete the selected preprocessing operation.
        """
        row = self.current_op_idx
        if row < 0:
            return

        name = self.tableModel.data_prepro[row].get('name')
        answer = QMessageBox.question(
            self,
            self.tr("Delete operation"),
            self.tr("Delete operation '%s'? Its settings will be lost.") % name,
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No)
        if answer != QMessageBox.StandardButton.Yes:
            return

        log.debug("slotDeleteOp -> %s" % row)
        self.tableModel.delItem(row)
        if row >= self.tableModel.rowCount():
            row -= 1
        self.updateOpView(row)


    def moveRow(self, row, new_row):
        """
        Move an operation from row to new_row.
        """
        if self.tableModel.moveItem(row, new_row):
            self.updateOpView(new_row)
            return True
        return False


    @Slot(bool)
    def slotOpUp(self):
        """
        Move the selected operation before the previous one.
        """
        row = self.current_op_idx
        if row <= 0:
            return False
        return self.moveRow(row, row - 1)


    @Slot(bool)
    def slotOpDown(self):
        """
        Move the selected operation after the next one.
        """
        row = self.current_op_idx
        if row < 0 or row >= self.tableModel.rowCount() - 1:
            return False
        return self.moveRow(row, row + 1)


    @Slot()
    def slotOpName(self):
        """
        Rename the selected operation.
        """
        row = self.current_op_idx
        if self._updating_view or row < 0:
            return
        old_name = self.tableModel.data_prepro[row].get('name')
        new_name = str(self.lineEditName.text())
        if new_name == old_name:
            return
        for i, op in enumerate(self.tableModel.data_prepro):
            if i != row and op.get('name') == new_name:
                QMessageBox.warning(self, self.tr("Warning"),
                                    self.tr("Name '%s' is already used by another operation.")
                                    % new_name)
                self.lineEditName.setText(old_name)
                return
        self.tableModel.setData(self.tableModel.index(row, 0), new_name,
                                Qt.ItemDataRole.DisplayRole)


    @Slot(int)
    def slotOpVerbosity(self, value):
        if not self._updating_view and self.current_op_idx >= 0:
            self.tableModel.setData(self.tableModel.index(self.current_op_idx, 2),
                                    value, Qt.ItemDataRole.DisplayRole)


    @Slot(int)
    def slotOpVisualization(self, value):
        if not self._updating_view and self.current_op_idx >= 0:
            self.tableModel.setData(self.tableModel.index(self.current_op_idx, 3),
                                    value, Qt.ItemDataRole.DisplayRole)


    @Slot(str)
    def slotOpNotes(self, text):
        if not self._updating_view and self.current_op_idx >= 0:
            self.tableModel.setData(self.tableModel.index(self.current_op_idx, 4),
                                    text, Qt.ItemDataRole.DisplayRole)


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

        n_ops = self.tableModel.rowCount()
        self.pushButtonDelete.setEnabled(idx >= 0)
        self.pushButtonUp.setEnabled(idx > 0)
        self.pushButtonDown.setEnabled(0 <= idx < n_ops - 1)
        self.pipelineView.setCurrent(idx)

        op = self.modelPipeline.getOp(idx) if idx >= 0 else None
        if op is None:
            self.groupBoxOperation.hide()
            return

        self.groupBoxOperation.show()
        self._updating_view = True
        try:
            self.lineEditName.setText(str(op.get('name', '')))
            self.labelTypeValue.setText(
                str(self.op_descr.get(op.get('op_type'), op.get('op_type', ''))))
            self.labelTypeIcon.setPixmap(
                _opIcon(op.get('op_type')).pixmap(22, 22))
            for spin, key in ((self.spinBoxVerbosity, 'verbosity'),
                              (self.spinBoxVisualization, 'visualization')):
                try:
                    spin.setValue(int(op.get(key, 1)))
                except (TypeError, ValueError):
                    spin.setValue(1)
            self.lineEditNotes.setText(str(op.get('notes') or ''))
            if op.get('op_type') in ('user_defined', 'user'):
                self.labelUserHint.setText(
                    self.tr("This operation calls cs_user_mesh_modify(mesh, op_name) "
                            "with op_name = \"%s\" (SRC/cs_user_mesh.cpp).")
                    % op.get('name', ''))
                self.labelUserHint.show()
            else:
                self.labelUserHint.hide()
        finally:
            self._updating_view = False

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

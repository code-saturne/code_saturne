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
- NotebookView
"""

#-------------------------------------------------------------------------------
# Library modules import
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

from code_saturne.model.Common import LABEL_LENGTH_MAX, GuiParam, GuiLabelManager
from code_saturne.gui.base.QtPage import DoubleValidator, RegExpValidator
from code_saturne.gui.base.QtPage import LabelDelegate, ComboDelegate
from code_saturne.gui.base.ValueLineEdit import ValueValidator
from code_saturne.gui.case.NotebookForm import Ui_NotebookForm
from code_saturne.model.NotebookModel import NotebookModel, VALUE_TYPES

if QT_API == "PYQT6":
    from code_saturne.gui.case import resources_pages_rc

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("NotebookView")
log.setLevel(GuiParam.DEBUG)

#-------------------------------------------------------------------------------
# List of labels which are forbidden as notebook variables names
#-------------------------------------------------------------------------------

_forbidden_labels = GuiLabelManager().getForbidden("notebook")

#-------------------------------------------------------------------------------
# item class
#-------------------------------------------------------------------------------

class item_class(object):
    '''
    custom data object
    '''
    def __init__(self, idx, name, vtype, value, oturns_var, editable, restart,
                 log, description):
        self.index   = idx
        self.name    = name
        self.vtype   = vtype
        self.value   = value
        self.oturns  = oturns_var
        self.edit    = editable
        self.restart = restart
        self.log     = log
        self.descr   = description


    def __repr__(self):
        return ("index : %s // variable : %s // type : %s // value : %s // " \
                "used with openturns : %s // editable : %s // " \
                "read from restart : %s // log : %s //" \
                % (str(self.index), str(self.name), str(self.vtype), \
                   str(self.value), str(self.oturns), str(self.edit), \
                   str(self.restart), str(self.log)))

#-------------------------------------------------------------------------------
# Treeitem class
#-------------------------------------------------------------------------------

class TreeItem(object):
    '''
    a python object used to return row/column data, and keep note of
    it's parents and/or children
    '''
    def __init__(self, item, header, parentItem):
        self.item = item
        self.parentItem = parentItem
        self.header = header
        self.childItems = []


    def appendChild(self, item):
        self.childItems.append(item)


    def child(self, row):
        return self.childItems[row]


    def childCount(self):
        return len(self.childItems)


    def columnCount(self):
        return 8


    def data(self, column, role):
        if self.item is None:
            if column == 0:
                return self.header
            else:
                return None
        else:
            if column == 0 and role == Qt.ItemDataRole.DisplayRole:
                return self.item.name
            elif column == 1 and role == Qt.ItemDataRole.DisplayRole:
                return self.item.vtype
            elif column == 2 and role == Qt.ItemDataRole.DisplayRole:
                return self.item.value
            elif column == 3 and role == Qt.ItemDataRole.DisplayRole:
                return self.item.oturns
            elif column == 4 and role == Qt.ItemDataRole.DisplayRole:
                return self.item.edit
            elif column == 5 and role == Qt.ItemDataRole.DisplayRole:
                return self.item.restart
            elif column == 6 and role == Qt.ItemDataRole.DisplayRole:
                return self.item.log
            elif column == 7 and role == Qt.ItemDataRole.DisplayRole:
                return self.item.descr
        return None


    def parent(self):
        return self.parentItem


    def row(self):
        if self.parentItem:
            return self.parentItem.childItems.index(self)
        return 0


    def __repr__(self):
        msg = "TreeItem: item : %s\n" % repr(self.item)

        if self.parentItem:
            msg += "parentItem : %s\n" % str(self.parentItem.header)
        else:
            msg += "parentItem : ALL\n"

        msg += "childItems : "
        for child in self.childItems:
            msg += child.header + " "
        msg += "\n"

        return msg


#-------------------------------------------------------------------------------
# Delegate for variable types
#-------------------------------------------------------------------------------

class NotebookTypeDelegate(QItemDelegate):
    """
    Delegate for notebook variable types. Types to which the current
    value of the variable can not be converted are shown but disabled,
    with the reason in their tooltip, so that such a change can not be
    requested.
    """

    def __init__(self, parent, xml_model):
        super(NotebookTypeDelegate, self).__init__(parent)
        self.parent = parent
        self.mdl    = xml_model


    def createEditor(self, parent, option, index):
        editor = QComboBox(parent)
        value = index.internalPointer().item.value
        for vtype in VALUE_TYPES:
            editor.addItem(vtype)
            i = editor.findText(vtype)
            if self.mdl.convertValue(value, vtype) is None:
                editor.model().item(i).setEnabled(False)
                editor.setItemData(i,
                                   self.tr("The value %s can not be "
                                           "converted to type %s; "
                                           "change the value first.")
                                   % (value, vtype),
                                   Qt.ItemDataRole.ToolTipRole)
        editor.installEventFilter(self)
        return editor


    def setEditorData(self, comboBox, index):
        vtype = str(index.model().data(index, Qt.ItemDataRole.DisplayRole))
        i = comboBox.findText(vtype)
        if i > -1:
            comboBox.setCurrentIndex(i)


    def setModelData(self, comboBox, model, index):
        # The type is applied to the selected variables whose value
        # can be converted to it; the others keep their type.
        vtype = comboBox.currentText()
        selectionModel = self.parent.selectionModel()
        for idx in selectionModel.selectedIndexes():
            if idx.column() == index.column():
                value = idx.internalPointer().item.value
                if self.mdl.convertValue(value, vtype) is not None:
                    model.setData(idx, vtype, Qt.ItemDataRole.DisplayRole)

#-------------------------------------------------------------------------------
# Delegate for variable values
#-------------------------------------------------------------------------------

class NotebookValueDelegate(QItemDelegate):
    """
    Delegate for notebook values, checked according to the type
    of each variable.
    """

    def __init__(self, parent, xml_model):
        super(NotebookValueDelegate, self).__init__(parent)
        self.parent = parent
        self.mdl    = xml_model


    def __valueType(self, index):
        return self.mdl.getVariableType(index.internalPointer().item.index)


    def createEditor(self, parent, option, index):
        editor = QLineEdit(parent)
        validator = ValueValidator(editor, self.__valueType(index))
        editor.setValidator(validator)
        editor.setStatusTip(self.tr("Value of type %s")
                            % self.__valueType(index))
        return editor


    def setEditorData(self, editor, index):
        editor.setAutoFillBackground(True)
        value = index.model().data(index, Qt.ItemDataRole.DisplayRole)
        editor.setText(str(value))


    def setModelData(self, editor, model, index):
        if not editor.hasAcceptableInput():
            return

        # The value is applied to the selected variables of the same type
        vtype = self.__valueType(index)
        selectionModel = self.parent.selectionModel()
        for idx in selectionModel.selectedIndexes():
            if idx.column() == index.column():
                if self.__valueType(idx) == vtype:
                    model.setData(idx, editor.text(),
                                  Qt.ItemDataRole.DisplayRole)

#-------------------------------------------------------------------------------
# StandarItemModelOutput class
#-------------------------------------------------------------------------------

class VariableStandardItemModel(QAbstractItemModel):

    def __init__(self, parent, case, mdl):
        """
        """
        QAbstractItemModel.__init__(self)

        self.parent_widget = parent
        self.case   = case
        self.mdl    = mdl

        self.rootItem = TreeItem(None, "ALL", None)
        self.parents = {0 : self.rootItem}

        self.disabledItem = []
        self.populateModel()


    def columnCount(self, parent = None):
        if parent and parent.isValid():
            return parent.internalPointer().columnCount()
        else:
            return 8


    def data(self, index, role):
        if not index.isValid():
            return None

        item = index.internalPointer()

        # ToolTips
        if role == Qt.ItemDataRole.ToolTipRole:
            return None

        # StatusTips
        if role == Qt.ItemDataRole.StatusTipRole:
            if index.column() == 0:
                return self.tr("variable name")
            elif index.column() == 1:
                return self.tr("type (real, integer or string)")
            elif index.column() == 2:
                return self.tr("value")
            elif index.column() == 3:
                return self.tr("OpenTurns Variable")
            elif index.column() == 4:
                return self.tr("Editable")
            elif index.column() == 5:
                return self.tr("Read from restart")
            elif index.column() == 6:
                return self.tr("Print to default log file")
            elif index.column() == 7:
                return self.tr("Description")

        # Display
        if role == Qt.ItemDataRole.DisplayRole:
            return item.data(index.column(), role)

        return None


    def flags(self, index):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled

        # disable item
        if (index.row(), index.column()) in self.disabledItem:
            return Qt.ItemFlag.ItemIsEnabled

        if index.column() == 4:
            if "Yes" in self.mdl.getVariableOt(index.row()):
                return Qt.ItemFlag.NoItemFlags
            else:
                return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEditable
        else:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEditable


    def headerData(self, section, orientation, role):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            if section == 0:
                return self.tr("Variable name")
            elif section == 1:
                return self.tr("Type")
            elif section == 2:
                return self.tr("Value")
            elif section == 3:
                return self.tr("OpenTurns\nVariable")
            elif section == 4:
                return self.tr("Editable")
            elif section == 5:
                return self.tr("Read at\nrestart")
            elif section == 6:
                return self.tr("Print to default\nlog file")
            elif section == 7:
                return self.tr("Description")
        return None


    def index(self, row, column, parent = QModelIndex()):
        if not self.hasIndex(row, column, parent):
            return QModelIndex()

        if not parent.isValid():
            parentItem = self.rootItem
        else:
            parentItem = parent.internalPointer()

        try:
            childItem = parentItem.child(row)
        except:
            childItem = None

        if childItem:
            return self.createIndex(row, column, childItem)
        else:
            return QModelIndex()


    def parent(self, index):
        if not index.isValid():
            return QModelIndex()

        childItem = index.internalPointer()
        if not childItem:
            return QModelIndex()

        parentItem = childItem.parent()

        if parentItem == self.rootItem:
            return QModelIndex()

        return self.createIndex(parentItem.row(), 0, parentItem)


    def rowCount(self, parent=QModelIndex()):
        if parent.column() > 0:
            return 0
        if not parent.isValid():
            p_Item = self.rootItem
        else:
            p_Item = parent.internalPointer()
        return p_Item.childCount()


    def populateModel(self):
        for idx in self.mdl.getVarList():
            parentItem = self.rootItem
            cname   = self.mdl.getVariableName(idx)
            vtype   = self.mdl.getVariableType(idx)
            value   = self.mdl.getVariableValue(idx)
            oturns  = self.mdl.getVariableOt(idx)
            edit    = self.mdl.getVariableEditable(idx)
            restart = self.mdl.getVariableRestart(idx)
            log     = self.mdl.getVariableLog(idx)
            descr   = self.mdl.getVariableDescription(idx)
            item = item_class(idx, cname, vtype, value, oturns, edit, restart,
                              log, descr)
            new_item = TreeItem(item, cname, parentItem)
            parentItem.appendChild(new_item)


    def setData(self, index, value, role=None):
        item = index.internalPointer()

        if index.column() == 0:
            v = str(value)
            item.item.name = v
            self.mdl.setVariableName(item.item.index, item.item.name)

        elif index.column() == 1:
            # Types to which the value can not be converted are disabled
            # by the delegate, so the change is accepted here.
            vtype = str(value)
            if self.mdl.setVariableType(item.item.index, vtype):
                item.item.vtype = vtype
                item.item.value = self.mdl.getVariableValue(item.item.index)

        elif index.column() == 2:
            # The value is checked by the delegate for the variable type
            value = str(value)
            item.item.value = value
            self.mdl.setVariableValue(item.item.value, idx=item.item.index)

        elif index.column() == 3:
            value = str(value)
            item.item.oturns = value
            self.mdl.setVariableOt(item.item.index, item.item.oturns)
            # Input OT variables not editable and not written in log file
            if value == "Yes: Input":
                item.item.edit = "No"
                self.mdl.setVariableEditable(item.item.index, item.item.edit)
                item.item.log = "No"
                self.mdl.setVariableLog(item.item.index, item.item.log)
            # Output OT variables are editable and written in log file
            elif value == "Yes: Output":
                item.item.edit = "Yes"
                self.mdl.setVariableEditable(item.item.index, item.item.edit)
                # value already set to Yes in model
                item.item.log = "Yes"

        elif index.column() == 4:
            editable = str(value)
            item.item.edit = editable
            self.mdl.setVariableEditable(item.item.index, item.item.edit)
            if editable == "Yes":
                # value already set to Yes in model
                item.item.log = "Yes"

        elif index.column() == 5:
            restart = str(value)
            item.item.restart = restart
            self.mdl.setVariableRestart(item.item.restart, idx=item.item.index)

        elif index.column() == 6:
            log = str(value)
            item.item.log = log
            self.mdl.setVariableLog(item.item.index, item.item.log)

        elif index.column() == 7:
            description = str(value)
            item.item.descr = description
            self.mdl.setVariableDescription(item.item.index, item.item.descr)

        # Here we could simply use index as top_lft and bottom_right, but
        # we update the whole line in case future changes require it.
        top_left = index.sibling(index.row(), 0)
        bottom_right = index.sibling(index.row(), self.columnCount() - 1)
        self.dataChanged.emit(top_left, bottom_right)

        return True


#-------------------------------------------------------------------------------
# Main class
#-------------------------------------------------------------------------------

class NotebookView(QWidget, Ui_NotebookForm):
    """
    Class to open the Notebook Page.
    """

    def __init__(self, parent, case):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_NotebookForm.__init__(self)
        self.setupUi(self)

        self.case = case
        self.parent_widget = parent
        self.case.undoStopGlobal()
        self.mdl = NotebookModel(self.case)

        self.modelVar = VariableStandardItemModel(self.parent_widget, self.case, self.mdl)
        self.treeViewNotebook.setModel(self.modelVar)
        self.treeViewNotebook.setAlternatingRowColors(True)
        self.treeViewNotebook.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectItems)
        self.treeViewNotebook.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.treeViewNotebook.setEditTriggers(QAbstractItemView.EditTrigger.DoubleClicked)
        self.treeViewNotebook.expandAll()
        self.treeViewNotebook.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.treeViewNotebook.setDragEnabled(False)

        nameDelegate = LabelDelegate(self.treeViewNotebook,
                                     xml_model=self.mdl,
                                     forbidden_labels=_forbidden_labels)
        self.treeViewNotebook.setItemDelegateForColumn(0, nameDelegate)

        typeDelegate = NotebookTypeDelegate(self.treeViewNotebook, self.mdl)
        self.treeViewNotebook.setItemDelegateForColumn(1, typeDelegate)

        valDelegate = NotebookValueDelegate(self.treeViewNotebook, self.mdl)
        self.treeViewNotebook.setItemDelegateForColumn(2, valDelegate)

        OTOptions = ["No", "Yes: Input", "Yes: Output"]
        otvalDelegate = ComboDelegate(self.treeViewNotebook,
                                      opts_list=OTOptions)
        self.treeViewNotebook.setItemDelegateForColumn(3, otvalDelegate)

        EditableOptions = ["No","Yes"]
        editableDelegate = ComboDelegate(self.treeViewNotebook,
                                         opts_list=EditableOptions)
        self.treeViewNotebook.setItemDelegateForColumn(4, editableDelegate)

        RestartOptions = ["Yes","No"]
        restartDelegate = ComboDelegate(self.treeViewNotebook,
                                        opts_list=RestartOptions)
        self.treeViewNotebook.setItemDelegateForColumn(5, restartDelegate)

        LogOptions = ["No","Yes"]
        logDelegate = ComboDelegate(self.treeViewNotebook,
                                    opts_list=LogOptions)
        self.treeViewNotebook.setItemDelegateForColumn(6, logDelegate)

        descriptionDelegate = LabelDelegate(self.treeViewNotebook)
        self.treeViewNotebook.setItemDelegateForColumn(7, descriptionDelegate)

        self.treeViewNotebook.resizeColumnToContents(0)
        self.treeViewNotebook.resizeColumnToContents(1)
        self.treeViewNotebook.resizeColumnToContents(3)
        self.treeViewNotebook.resizeColumnToContents(5)
        self.treeViewNotebook.resizeColumnToContents(6)
        self.treeViewNotebook.resizeColumnToContents(7)

        # Connections
        self.toolButtonAdd.clicked.connect(self.slotAddVariable)
        self.toolButtonDelete.clicked.connect(self.slotDeleteVariable)
        self.toolButtonImport.clicked.connect(self.slotImportVariable)

        self.modelVar.dataChanged.connect(self.dataChanged)

        self.case.undoStartGlobal()


    def dataChanged(self):
        # Keep the type column wide enough for its longest value
        self.treeViewNotebook.resizeColumnToContents(1)
        self.update()


    def __resetModel(self):
        """
        Rebuild the table model after variables were added or removed.
        """
        self.modelVar = VariableStandardItemModel(self.parent_widget, self.case, self.mdl)
        self.treeViewNotebook.setModel(self.modelVar)
        self.treeViewNotebook.expandAll()
        self.modelVar.dataChanged.connect(self.dataChanged)
        self.treeViewNotebook.resizeColumnToContents(1)


    @Slot()
    def slotAddVariable(self):
        """
        Add one variable
        """
        self.mdl.addVariable()
        self.__resetModel()


    @Slot()
    def slotDeleteVariable(self):
        """
        Just delete the current selected entries from the Hlist and
        of course from the XML file.
        """
        current = self.treeViewNotebook.currentIndex()
        idx = current.row()
        self.mdl.deleteVariable(idx)
        self.__resetModel()


    @Slot()
    def slotImportVariable(self):
        """
        select a csv/txt file to add and update variables
        """
        log.debug("slotImportVariable")

        data = self.case['data_path']
        title = self.tr("variable(s) file")
        filetypes = self.tr("csv file (*.csv);;txt file (*.txt);;All Files (*)")
        fle = QFileDialog.getOpenFileName(self, title, data, filetypes)[0]
        fle = str(fle)
        if not fle:
            return
        fle = os.path.abspath(fle)

        self.mdl.ImportVariableFromFile(fle)
        self.__resetModel()


#-------------------------------------------------------------------------------
# Testing part
#-------------------------------------------------------------------------------


if __name__ == "__main__":
    pass


#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

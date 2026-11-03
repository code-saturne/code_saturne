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
- StandardItemModelCoals
- StandardItemModelClasses
- StandardItemModelOxidant
- StandardItemModelRefusal
- CoalCombustionView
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

from code_saturne.model.Common import LABEL_LENGTH_MAX, GuiParam
from code_saturne.model.NotebookModel import NotebookModel
from code_saturne.gui.base.QtPage import ComboModel, DoubleValidator, RegExpValidator
from code_saturne.gui.base.QtPage import from_qvariant

from code_saturne.gui.case.CoalCombustionForm import Ui_CoalCombustionForm
from code_saturne.model.Boundary import Boundary
from code_saturne.model.CoalCombustionModel import CoalCombustionModel

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("CoalCombustionView")
log.setLevel(GuiParam.DEBUG)

#-------------------------------------------------------------------------------
# Line edit delegate for the label fel
#-------------------------------------------------------------------------------

class LabelFuelDelegate(QItemDelegate):
    """
    Use of a QLineEdit in the table.
    """
    def __init__(self, parent=None):
        QItemDelegate.__init__(self, parent)
        self.parent = parent
        self.old_plabel = ""


    def createEditor(self, parent, option, index):
        editor = QLineEdit(parent)
        self.old_label = ""
        rx = "[_A-Za-z0-9 \(\)]{1," + str(LABEL_LENGTH_MAX-1) + "}"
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

            if new_plabel in model.mdl.getLabelIdList():
                default = {}
                default['label']  = self.old_plabel
                default['list']   = model.mdl.getLabelIdList()
                default['regexp'] = self.regExp
                log.debug("setModelData -> default = %s" % default)

                from code_saturne.gui.case.VerifyExistenceLabelDialogView import VerifyExistenceLabelDialogView
                dialog = VerifyExistenceLabelDialogView(self.parent, default)
                if dialog.exec():
                    result = dialog.get_result()
                    new_plabel = result['label']
                    log.debug("setModelData -> result = %s" % result)
                else:
                    new_plabel = self.old_plabel

            model.setData(index, str(new_plabel), Qt.ItemDataRole.DisplayRole)

#-------------------------------------------------------------------------------
# Combo box delegate for the fuel type
#-------------------------------------------------------------------------------

class TypeFuelDelegate(QItemDelegate):
    """
    Use of a combo box in the table.
    """
    def __init__(self, parent=None, xml_model=None):
        super(TypeFuelDelegate, self).__init__(parent)
        self.parent = parent
        self.mdl = xml_model


    def createEditor(self, parent, option, index):
        editor = QComboBox(parent)
        editor.addItem("biomass")
        editor.addItem("coal")
        editor.installEventFilter(self)
        return editor


    def setEditorData(self, comboBox, index):
        dico = {"biomass": 0, "coal": 1}
        row = index.row()
        string = index.model().dataCoals[row]['type']
        idx = dico[string]
        comboBox.setCurrentIndex(idx)


    def setModelData(self, comboBox, model, index):
        value = comboBox.currentText()
        selectionModel = self.parent.selectionModel()
        for idx in selectionModel.selectedIndexes():
            if idx.column() == index.column():
                model.setData(idx, value, Qt.ItemDataRole.DisplayRole)


    def paint(self, painter, option, index):
        row = index.row()
        fueltype = index.model().dataCoals[row]['type']
        isValid = fueltype != None and fueltype != ''

        if isValid:
            QItemDelegate.paint(self, painter, option, index)
        else:
            painter.save()
            # set background color
            if option.state & QStyle.StateFlag.State_Selected:
                painter.setBrush(QBrush(Qt.GlobalColor.darkRed))
            else:
                painter.setBrush(QBrush(Qt.GlobalColor.red))
            # set text color
            painter.setPen(QPen(Qt.PenStyle.NoPen))
            painter.drawRect(option.rect)
            painter.setPen(QPen(Qt.GlobalColor.black))
            value = index.data(Qt.ItemDataRole.DisplayRole)
            if value.isValid():
                text = str(value)
                painter.drawText(option.rect, Qt.AlignmentFlag.AlignLeft, text)
            painter.restore()

#-------------------------------------------------------------------------------
# Delegate for diameter
#-------------------------------------------------------------------------------

class DiameterDelegate(QItemDelegate):
    def __init__(self, parent):
        super(DiameterDelegate, self).__init__(parent)
        self.parent = parent


    def createEditor(self, parent, option, index):
        editor = QLineEdit(parent)
        v = DoubleValidator(editor, min=0.)
        v.setExclusiveMin()
        editor.setValidator(v)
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
# Delegate for refusal
#-------------------------------------------------------------------------------

class RefusalDelegate(QItemDelegate):
    def __init__(self, parent):
        super(RefusalDelegate, self).__init__(parent)
        self.parent = parent


    def createEditor(self, parent, option, index):
        editor = QLineEdit(parent)
        v = DoubleValidator(editor, min=0.)
        v.setExclusiveMin()
        editor.setValidator(v)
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
# Delegate for oxidant composition
#-------------------------------------------------------------------------------

class OxidantDelegate(QItemDelegate):
    def __init__(self, parent):
        super(OxidantDelegate, self).__init__(parent)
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
        if editor.validator().state == QValidator.State.Acceptable:
            value = from_qvariant(editor.text(), float)
            model.setData(index, value, Qt.ItemDataRole.DisplayRole)

#-------------------------------------------------------------------------------
# StandarItemModel for Coals
#-------------------------------------------------------------------------------

class StandardItemModelCoals(QStandardItemModel):
    def __init__(self, mdl):
        """
        """
        QStandardItemModel.__init__(self)
        self.headers = [self.tr("Name"), self.tr("Type")]
        self.setColumnCount(len(self.headers))
        self.mdl = mdl
        self.dataCoals = []
        self.defaultItem = []
        self.populateModel()


    def populateModel(self):
        self.dicoV2M= {"biomass": 'biomass',
                       "coal" : 'coal'}
        self.dicoM2V= {"biomass" : 'biomass',
                       "coal" : 'coal'}
        for id in self.mdl.getFuelIdList():
            row = self.rowCount()
            self.setRowCount(row + 1)

            dico  = {}
            dico['name'] = self.mdl.getFuelLabel(id)
            dico['type'] = self.mdl.getFuelType(id)

            self.dataCoals.append(dico)
            if int(id) < 0:
                self.defaultItem.append(row)
            log.debug("populateModel-> dataSolver = %s" % dico)


    def data(self, index, role):
        if not index.isValid():
            return None

        if role == Qt.ItemDataRole.DisplayRole:
            row = index.row()
            col = index.column()
            dico = self.dataCoals[row]

            if index.column() == 0:
                return dico['name']
            elif index.column() == 1:
                return self.dicoM2V[dico['type']]
            else:
                return None

        elif role == Qt.ItemDataRole.TextAlignmentRole:
            return Qt.AlignmentFlag.AlignCenter

        return None


    def flags(self, index):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled
        else:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEditable


    def headerData(self, section, orientation, role):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            return self.headers[section]
        return None


    def setData(self, index, value, role):
        # Update the row in the table
        row = index.row()
        col = index.column()

        # Label
        if col == 0:
            old_plabel = self.dataCoals[row]['name']
            new_plabel = str(value)
            self.dataCoals[row]['name'] = new_plabel
            self.mdl.setFuelLabel(row + 1, new_plabel)

        elif col == 1:
            self.dataCoals[row]['type'] = self.dicoV2M[str(value)]
            self.mdl.setFuelType(row + 1, self.dataCoals[row]['type'])

        self.dataChanged.emit(index, index)
        return True


    def addItem(self, name = None, fuel_type = None):
        """
        Add a row in the table.
        """
        dico = {}
        if (name != None and fuel_type != None):
            dico['name'] = name
            dico['type'] = fuel_type
        else:
            self.mdl.createCoal()
            number = self.mdl.getCoalNumber()
            dico['name'] = self.mdl.getFuelLabel(number)
            dico['type'] = self.mdl.getFuelType(number)
        self.dataCoals.append(dico)

        row = self.rowCount()
        self.setRowCount(row+1)


    def getItem(self, row):
        """
        Returns the name of the fuel file.
        """
        return self.dataCoals[row]


    def deleteItem(self, row):
        """
        Delete the row in the model
        """
        del self.dataCoals[row]
        row = self.rowCount()
        self.setRowCount(row-1)


    def deleteAll(self):
        """
        Delete all the rows in the model
        """
        self.dataCoals = []
        self.setRowCount(0)


#-------------------------------------------------------------------------------
# StandarItemModel for Coal Classes
#-------------------------------------------------------------------------------

class StandardItemModelClasses(QStandardItemModel):
    def __init__(self, model, fuel):
        """
        """
        QStandardItemModel.__init__(self)
        self.model = model
        self.fuel = fuel
        diameter_type = self.model.getDiameterType(self.fuel)

        if diameter_type == 'automatic' :
            self.headers = [self.tr("class number"),
                            self.tr("Initial diameter (m)")]
        elif diameter_type == 'rosin-rammler_law':
            self.headers = [self.tr("class number"),
                            self.tr("Mass percent")]

        self.setColumnCount(len(self.headers))
        self.dataClasses = []


    def data(self, index, role):
        if not index.isValid():
            return None
        if role == Qt.ItemDataRole.DisplayRole:
            return self.dataClasses[index.row()][index.column()]
        return None


    def flags(self, index):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled
        elif index.column() == 1:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEditable
        else:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable


    def headerData(self, section, orientation, role):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            return self.headers[section]
        return None


    def setData(self, index, value, role):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled
        row = index.row()
        col = index.column()
        ClassId = row + 1

        if col == 1:
            newDiameter = from_qvariant(value, float)
            self.dataClasses[row][col] = newDiameter

            diameter_type = self.model.getDiameterType(self.fuel)
            if diameter_type == 'automatic' :
                self.model.setDiameter(self.fuel, ClassId, newDiameter)
            elif diameter_type == 'rosin-rammler_law':
                self.model.setMassPercent(self.fuel, ClassId, newDiameter)

        self.dataChanged.emit(index, index)
        return True


    def addItem(self, num, diameter):
        """
        Add a row in the table.
        """
        label = "Class " + str(num)
        item = [label, diameter]
        self.dataClasses.append(item)
        row = self.rowCount()
        self.setRowCount(row+1)


    def getItem(self, row):
        return self.dataClasses[row]


    def deleteRow(self, row):
        """
        Delete the row in the model
        """
        del self.dataClasses[row]
        row = self.rowCount()
        self.setRowCount(row-1)


    def deleteAll(self):
        """
        Delete all the rows in the model
        """
        self.dataClasses = []
        self.setRowCount(0)

#-------------------------------------------------------------------------------
# StandarItemModel for Oxidant
#-------------------------------------------------------------------------------

class StandardItemModelOxidant(QStandardItemModel):
    def __init__(self, model):
        """
        """
        QStandardItemModel.__init__(self)
        self.headers = [self.tr("Oxidant\nnumber"),
                        self.tr("     O2      "),
                        self.tr("     N2      "),
                        self.tr("     H2O     "),
                        self.tr("     CO2     ")]
        self.setColumnCount(len(self.headers))
        self.dataClasses = []
        self.model = model


    def data(self, index, role):
        if not index.isValid():
            return None
        if role == Qt.ItemDataRole.DisplayRole:
            return self.dataClasses[index.row()][index.column()]
        return None


    def flags(self, index):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled
        elif index.column() != 0:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEditable
        else:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable


    def headerData(self, section, orientation, role):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            return self.headers[section]
        return None


    def setData(self, index, value, role):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled
        row = index.row()
        col = index.column()
        v = from_qvariant(value, float)
        self.dataClasses[row][col] = v
        oxId = row + 1

        if col == 1:
            self.model.setElementComposition(oxId, "O2", v)
        elif col == 2:
            self.model.setElementComposition(oxId, "N2", v)
        elif col == 3:
            self.model.setElementComposition(oxId, "H2O", v)
        elif col == 4:
            self.model.setElementComposition(oxId, "CO2", v)

        self.dataChanged.emit(index, index)
        return True


    def addItem(self, num):
        """
        Add a row in the table.
        """
        label = str(num)
        O2  = self.model.getElementComposition(num, "O2")
        N2  = self.model.getElementComposition(num, "N2")
        H2O = self.model.getElementComposition(num, "H2O")
        CO2 = self.model.getElementComposition(num, "CO2")
        item = [label, O2, N2, H2O, CO2]
        self.dataClasses.append(item)
        row = self.rowCount()
        self.setRowCount(row + 1)


    def getItem(self, row):
        return self.dataClasses[row]


    def deleteRow(self, row):
        """
        Delete the row in the model
        """
        del self.dataClasses[row]
        row = self.rowCount()
        self.setRowCount(row-1)
        self.model.deleteOxidant(row+1)

    def deleteAll(self):
        """
        Delete all the rows in the model
        """
        self.dataClasses = []
        self.setRowCount(0)


#-------------------------------------------------------------------------------
# StandarItemModel for Refusal
#-------------------------------------------------------------------------------

class StandardItemModelRefusal(QStandardItemModel):
    def __init__(self, model, fuel):
        """
        """
        QStandardItemModel.__init__(self)
        self.headers = [self.tr("Refusal"),
                        self.tr("diameter (m)"),
                        self.tr("value")]
        self.setColumnCount(len(self.headers))
        self.dataClasses = []
        self.model = model
        self.fuel = fuel


    def data(self, index, role):
        if not index.isValid():
            return None
        if role == Qt.ItemDataRole.DisplayRole:
            return self.dataClasses[index.row()][index.column()]
        return None


    def flags(self, index):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled
        elif index.column() != 0:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEditable
        else:
            return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable


    def headerData(self, section, orientation, role):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            return self.headers[section]
        return None


    def setData(self, index, value, role):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled
        row = index.row()
        col = index.column()
        v = from_qvariant(value, float)
        self.dataClasses[row][col] = v

        if col == 1:
            self.model.setRefusalDiameter(self.fuel, row+1, v)
        elif col == 2:
            self.model.setRefusalValue(self.fuel, row+1, v)

        self.dataChanged.emit(index, index)
        return True


    def addItem(self, num, item):
        """
        Add a row in the table.
        """
        label = str(num)
        self.dataClasses.append(item)
        row = self.rowCount()
        self.setRowCount(row+1)


    def getItem(self, row):
        return self.dataClasses[row]


    def deleteRow(self, row):
        """
        Delete the row in the model
        """
        del self.dataClasses[row]
        row = self.rowCount()
        self.setRowCount(row-1)
        self.model.deleteRefusal(self.fuel, row+1)

    def deleteAll(self):
        """
        Delete all the rows in the model
        """
        self.dataClasses = []
        self.setRowCount(0)

#-------------------------------------------------------------------------------
# Main class
#-------------------------------------------------------------------------------

class CoalCombustionView(QWidget, Ui_CoalCombustionForm):
    """
    """
    def __init__(self, parent, case, stbar):
        """
        Constructor
        """
        QWidget.__init__(self, parent)

        Ui_CoalCombustionForm.__init__(self)
        self.setupUi(self)

        self.case = case
        self.notebook = NotebookModel(self.case)
        self.case.undoStopGlobal()

        self.stbar = stbar

        self.model = CoalCombustionModel(self.case)

        # widgets layout.
        self.fuel = 1

        # Models
        # ------
        self.modelCoals = StandardItemModelCoals(self.model)
        self.treeViewCoals.setModel(self.modelCoals)
        delegate_label_fuel = LabelFuelDelegate(self.treeViewCoals)
        delegate_type       = TypeFuelDelegate(self.treeViewCoals, self.model)
        self.treeViewCoals.setItemDelegateForColumn(0, delegate_label_fuel)
        self.treeViewCoals.setItemDelegateForColumn(1, delegate_type)

        self.modelClasses = StandardItemModelClasses(self.model, self.fuel)
        self.treeViewClasses.setModel(self.modelClasses)
        self.treeViewClasses.resizeColumnToContents(0)
        self.treeViewClasses.resizeColumnToContents(1)

        self.modelRefusal = StandardItemModelRefusal(self.model, self.fuel)
        self.treeViewRefusal.setModel(self.modelRefusal)
        self.treeViewRefusal.resizeColumnToContents(0)
        self.treeViewRefusal.resizeColumnToContents(1)
        self.treeViewRefusal.resizeColumnToContents(2)

        self.modelOxidants = StandardItemModelOxidant(self.model)
        self.tableViewOxidants.setModel(self.modelOxidants)
        self.tableViewOxidants.resizeColumnsToContents()
        self.tableViewOxidants.resizeRowsToContents()

        delegateDiameter = DiameterDelegate(self.treeViewClasses)
        self.treeViewClasses.setItemDelegateForColumn(1, delegateDiameter)
        delegateRefusal = RefusalDelegate(self.treeViewRefusal)
        self.treeViewRefusal.setItemDelegate(delegateRefusal)
        delegateOxidant = OxidantDelegate(self.tableViewOxidants)
        self.tableViewOxidants.setItemDelegate(delegateOxidant)

        # Combo box
        # ---------

        self.modelKineticModel = ComboModel(self.comboBoxKineticModel,2,1)
        self.modelKineticModel.addItem(self.tr("unused"),       "unused")
        self.modelKineticModel.addItem(self.tr("CO2 mass fraction transport"),
                                       "co2_ym_transport")

        self.modelPCI = ComboModel(self.comboBoxPCIList,3,1)
        self.modelPCI.addItem(self.tr("LHV"), "LHV")
        self.modelPCI.addItem(self.tr("HHV"), "HHV")
        self.modelPCI.addItem(self.tr("IGT correlation"), "IGT_correlation")

        self.modelPCIType = ComboModel(self.comboBoxPCIType,3,1)
        self.modelPCIType.addItem(self.tr("dry basis"),    "dry_basis")
        self.modelPCIType.addItem(self.tr("dry ash free"), "dry_ash_free")
        self.modelPCIType.addItem(self.tr("as received"),  "as_received")

        self.modelY1Y2 = ComboModel(self.comboBoxY1Y2,3,1)
        self.modelY1Y2.addItem(self.tr("user define"),       "user_define")
        self.modelY1Y2.addItem(self.tr("automatic CHONS"),   "automatic_CHONS")
        self.modelY1Y2.addItem(self.tr("automatic formula"), "automatic_formula")

        self.modelDiameter = ComboModel(self.comboBoxDiameter,2,1)
        self.modelDiameter.addItem(self.tr("user define"),       "automatic")
        self.modelDiameter.addItem(self.tr("Rosin-Rammler law"), "rosin-rammler_law")

        self.modelReactTypeO2 = ComboModel(self.comboBoxReactO2,2,1)
        self.modelReactTypeO2.addItem(self.tr("0.5"), "0.5")
        self.modelReactTypeO2.addItem(self.tr("1"),   "1")

        self.modelReactTypeCO2 = ComboModel(self.comboBoxReactCO2,2,1)
        self.modelReactTypeCO2.addItem(self.tr("0.5"), "0.5")
        self.modelReactTypeCO2.addItem(self.tr("1"),   "1")

        self.modelReactTypeH2O = ComboModel(self.comboBoxReactH2O,2,1)
        self.modelReactTypeH2O.addItem(self.tr("0.5"), "0.5")
        self.modelReactTypeH2O.addItem(self.tr("1"),   "1")

        self.modelOxidantType = ComboModel(self.comboBoxOxidant,2,1)
        self.modelOxidantType.addItem(self.tr("volumic percentage"), "volumic_percent")
        self.modelOxidantType.addItem(self.tr("molar"),              "molar")

        self.modelReburning = ComboModel(self.comboBoxReburning,3,1)
        self.modelReburning.addItem(self.tr("unused"), "unused")
        self.modelReburning.addItem(self.tr("Model of Chen et al."), "chen")
        self.modelReburning.addItem(self.tr("Model of Dimitriou et al."),
                                    "dimitriou")

        # -----------
        self.comboBoxKineticModel.activated[int].connect(self.slotKineticModel)
        self.treeViewCoals.clicked[QModelIndex].connect(self.slotSelectCoal)
        self.pushButtonAddCoal.clicked.connect(self.slotCreateCoal)
        self.pushButtonDeleteCoal.clicked.connect(self.slotDeleteCoal)
        self.pushButtonAddClass.clicked.connect(self.slotCreateClass)
        self.pushButtonDeleteClass.clicked.connect(self.slotDeleteClass)
        self.pushButtonAddRefusal.clicked.connect(self.slotCreateRefusal)
        self.pushButtonDeleteRefusal.clicked.connect(self.slotDeleteRefusal)
        self.comboBoxDiameter.activated[int].connect(self.slotDiameterType)
        self.pushButtonAddOxidant.clicked.connect(self.slotCreateOxidant)
        self.pushButtonDeleteOxidant.clicked.connect(self.slotDeleteOxidant)

        self.comboBoxPCIList.activated[int].connect(self.slotPCIChoice)
        self.comboBoxPCIType.activated[int].connect(self.slotPCIType)

        self.comboBoxY1Y2.activated[int].connect(self.slotY1Y2)

        self.comboBoxReactO2.activated[int].connect(self.slotReactTypeO2)
        self.comboBoxReactCO2.activated[int].connect(self.slotReactTypeCO2)
        self.comboBoxReactH2O.activated[int].connect(self.slotReactTypeH2O)
        self.comboBoxOxidant.activated[int].connect(self.slotOxidantType)
        self.comboBoxReburning.activated[int].connect(self.slotReburning)

        self.checkBoxNOxFormation.clicked[bool].connect(self.slotNOxFormation)
        self.checkBoxNOxFormationFeature.clicked[bool].connect(self.slotNOxFeature)
        self.checkBoxCO2Kinetics.clicked[bool].connect(self.slotCO2Kinetics)
        self.checkBoxH2OKinetics.clicked[bool].connect(self.slotH2OKinetics)

        self.tabWidget.currentChanged[int].connect(self.slotchanged)

        # ----------
        self.lineEditC.configure('real', min=0.0, max=100.0)
        self.lineEditC.setNotebookModel(self.notebook)
        self.lineEditC.bind(
            lambda: self.model.getComposition(self.fuel, "C"),
            lambda v: self.model.setComposition(self.fuel, "C", v))
        self.lineEditH.configure('real', min=0.0, max=100.0)
        self.lineEditH.setNotebookModel(self.notebook)
        self.lineEditH.bind(
            lambda: self.model.getComposition(self.fuel, "H"),
            lambda v: self.model.setComposition(self.fuel, "H", v))
        self.lineEditO.configure('real', min=0.0, max=100.0)
        self.lineEditO.setNotebookModel(self.notebook)
        self.lineEditO.bind(
            lambda: self.model.getComposition(self.fuel, "O"),
            lambda v: self.model.setComposition(self.fuel, "O", v))
        self.lineEditN.configure('real', min=0.0, max=100.0)
        self.lineEditN.setNotebookModel(self.notebook)
        self.lineEditN.bind(
            lambda: self.model.getComposition(self.fuel, "N"),
            lambda v: self.model.setComposition(self.fuel, "N", v))
        self.lineEditS.configure('real', min=0.0, max=100.0)
        self.lineEditS.setNotebookModel(self.notebook)
        self.lineEditS.bind(
            lambda: self.model.getComposition(self.fuel, "S"),
            lambda v: self.model.setComposition(self.fuel, "S", v))
        self.lineEditPCI.configure('real', min=0.0)
        self.lineEditPCI.setNotebookModel(self.notebook)
        self.lineEditPCI.bind(lambda: self.model.getPCIValue(self.fuel),
                              lambda v: self.model.setPCIValue(self.fuel, v))
        self.lineEditCp.configure('real', min=0.0)
        self.lineEditCp.setNotebookModel(self.notebook)
        self.lineEditCp.bind(
            lambda: self.model.getProperty(self.fuel, "specific_heat_average"),
            lambda v: self.model.setProperty(
                self.fuel, "specific_heat_average", v))
        self.lineEditThermalCond.configure('real', min=0.0)
        self.lineEditThermalCond.setNotebookModel(self.notebook)
        self.lineEditThermalCond.bind(
            lambda: self.model.getProperty(self.fuel, "thermal_conductivity"),
            lambda v: self.model.setProperty(
                self.fuel, "thermal_conductivity", v))
        self.lineEditDensity.configure('real', min=0.0)
        self.lineEditDensity.setNotebookModel(self.notebook)
        self.lineEditDensity.bind(
            lambda: self.model.getProperty(self.fuel, "density"),
            lambda v: self.model.setProperty(self.fuel, "density", v))
        self.lineEditMoisture.configure('real', min=0.0, max=100.0)
        self.lineEditMoisture.setNotebookModel(self.notebook)
        self.lineEditMoisture.bind(
            lambda: self.model.getProperty(self.fuel, "moisture"),
            lambda v: self.model.setProperty(self.fuel, "moisture", v))
        self.lineEditVolatileMatter.configure('real', min=0.0, max=100.0)
        self.lineEditVolatileMatter.setNotebookModel(self.notebook)
        self.lineEditVolatileMatter.bind(
            lambda: self.model.getProperty(self.fuel, "volatile_matter"),
            lambda v: self.model.setProperty(self.fuel, "volatile_matter", v))
        self.lineEditCCoke.configure('real', min=0.0, max=100.0)
        self.lineEditCCoke.setNotebookModel(self.notebook)
        self.lineEditCCoke.bind(
            lambda: self.model.getCokeComposition(self.fuel, "C"),
            lambda v: self.model.setCokeComposition(self.fuel, "C", v))
        self.lineEditHCoke.configure('real', min=0.0, max=100.0)
        self.lineEditHCoke.setNotebookModel(self.notebook)
        self.lineEditHCoke.bind(
            lambda: self.model.getCokeComposition(self.fuel, "H"),
            lambda v: self.model.setCokeComposition(self.fuel, "H", v))
        self.lineEditOCoke.configure('real', min=0.0, max=100.0)
        self.lineEditOCoke.setNotebookModel(self.notebook)
        self.lineEditOCoke.bind(
            lambda: self.model.getCokeComposition(self.fuel, "O"),
            lambda v: self.model.setCokeComposition(self.fuel, "O", v))
        self.lineEditNCoke.configure('real', min=0.0, max=100.0)
        self.lineEditNCoke.setNotebookModel(self.notebook)
        self.lineEditNCoke.bind(
            lambda: self.model.getCokeComposition(self.fuel, "N"),
            lambda v: self.model.setCokeComposition(self.fuel, "N", v))
        self.lineEditSCoke.configure('real', min=0.0, max=100.0)
        self.lineEditSCoke.setNotebookModel(self.notebook)
        self.lineEditSCoke.bind(
            lambda: self.model.getCokeComposition(self.fuel, "S"),
            lambda v: self.model.setCokeComposition(self.fuel, "S", v))

        self.lineEditAshesRatio.configure('real', min=0.0, max=100.0)
        self.lineEditAshesRatio.setNotebookModel(self.notebook)
        self.lineEditAshesRatio.bind(
            lambda: self.model.getProperty(self.fuel, "rate_of_ashes_on_mass"),
            lambda v: self.model.setProperty(
                self.fuel, "rate_of_ashes_on_mass", v))
        self.lineEditAshesEnthalpy.configure('real', min=0.0)
        self.lineEditAshesEnthalpy.setNotebookModel(self.notebook)
        self.lineEditAshesEnthalpy.bind(
            lambda: self.model.getProperty(self.fuel, "ashes_enthalpy"),
            lambda v: self.model.setProperty(self.fuel, "ashes_enthalpy", v))
        self.lineEditAshesCp.configure('real', min=0.0)
        self.lineEditAshesCp.setNotebookModel(self.notebook)
        self.lineEditAshesCp.bind(
            lambda: self.model.getProperty(
                self.fuel, "ashes_thermal_capacity"),
            lambda v: self.model.setProperty(
                self.fuel, "ashes_thermal_capacity", v))

        self.lineEditCoefY1.configure('real', min=0.0)
        self.lineEditCoefY1.setNotebookModel(self.notebook)
        self.lineEditCoefY1.bind(
            lambda: self.model.getY1StoichiometricCoefficient(self.fuel),
            lambda v: self.model.setY1StoichiometricCoefficient(self.fuel, v))
        self.lineEditCoefY2.configure('real', min=0.0)
        self.lineEditCoefY2.setNotebookModel(self.notebook)
        self.lineEditCoefY2.bind(
            lambda: self.model.getY2StoichiometricCoefficient(self.fuel),
            lambda v: self.model.setY2StoichiometricCoefficient(self.fuel, v))
        self.lineEditCoefA1.configure('real', min=0.0)
        self.lineEditCoefA1.setNotebookModel(self.notebook)
        self.lineEditCoefA1.bind(
            lambda: self.model.getDevolatilisationParameter(
                self.fuel, "A1_pre-exponential_factor"),
            lambda v: self.model.setDevolatilisationParameter(
                self.fuel, "A1_pre-exponential_factor", v))
        self.lineEditCoefA2.configure('real', min=0.0)
        self.lineEditCoefA2.setNotebookModel(self.notebook)
        self.lineEditCoefA2.bind(
            lambda: self.model.getDevolatilisationParameter(
                self.fuel, "A2_pre-exponential_factor"),
            lambda v: self.model.setDevolatilisationParameter(
                self.fuel, "A2_pre-exponential_factor", v))
        self.lineEditCoefE1.configure('real', min=0.0)
        self.lineEditCoefE1.setNotebookModel(self.notebook)
        self.lineEditCoefE1.bind(
            lambda: self.model.getDevolatilisationParameter(
                self.fuel, "E1_energy_of_activation"),
            lambda v: self.model.setDevolatilisationParameter(
                self.fuel, "E1_energy_of_activation", v))
        self.lineEditCoefE2.configure('real', min=0.0)
        self.lineEditCoefE2.setNotebookModel(self.notebook)
        self.lineEditCoefE2.bind(
            lambda: self.model.getDevolatilisationParameter(
                self.fuel, "E2_energy_of_activation"),
            lambda v: self.model.setDevolatilisationParameter(
                self.fuel, "E2_energy_of_activation", v))

        self.lineEditConstO2.configure('real', min=0.0)
        self.lineEditConstO2.setNotebookModel(self.notebook)
        self.lineEditConstO2.bind(
            lambda: self.model.getPreExponentialConstant(self.fuel, "O2"),
            lambda v: self.model.setPreExponentialConstant(self.fuel, "O2", v))
        self.lineEditEnergyO2.configure('real', min=0.0)
        self.lineEditEnergyO2.setNotebookModel(self.notebook)
        self.lineEditEnergyO2.bind(
            lambda: self.model.getEnergyOfActivation(self.fuel, "O2"),
            lambda v: self.model.setEnergyOfActivation(self.fuel, "O2", v))
        self.lineEditConstCO2.configure('real', min=0.0)
        self.lineEditConstCO2.setNotebookModel(self.notebook)
        self.lineEditConstCO2.bind(
            lambda: self.model.getPreExponentialConstant(self.fuel, "CO2"),
            lambda v: self.model.setPreExponentialConstant(
                self.fuel, "CO2", v))
        self.lineEditEnergyCO2.configure('real', min=0.0)
        self.lineEditEnergyCO2.setNotebookModel(self.notebook)
        self.lineEditEnergyCO2.bind(
            lambda: self.model.getEnergyOfActivation(self.fuel, "CO2"),
            lambda v: self.model.setEnergyOfActivation(self.fuel, "CO2", v))
        self.lineEditConstH2O.configure('real', min=0.0)
        self.lineEditConstH2O.setNotebookModel(self.notebook)
        self.lineEditConstH2O.bind(
            lambda: self.model.getPreExponentialConstant(self.fuel, "H2O"),
            lambda v: self.model.setPreExponentialConstant(
                self.fuel, "H2O", v))
        self.lineEditEnergyH2O.configure('real', min=0.0)
        self.lineEditEnergyH2O.setNotebookModel(self.notebook)
        self.lineEditEnergyH2O.bind(
            lambda: self.model.getEnergyOfActivation(self.fuel, "H2O"),
            lambda v: self.model.setEnergyOfActivation(self.fuel, "H2O", v))

        self.lineEditQPR.configure('real', min=0.0)
        self.lineEditQPR.setNotebookModel(self.notebook)
        self.lineEditQPR.bind(
            lambda: self.model.getNOxFormationParameter(
                self.fuel, 'nitrogen_fraction'),
            lambda v: self.model.setNOxFormationParameter(
                self.fuel, 'nitrogen_fraction', v))
        self.lineEditNitrogenConcentration.configure('real', min=0.0)
        self.lineEditNitrogenConcentration.setNotebookModel(self.notebook)
        self.lineEditNitrogenConcentration.bind(
            lambda: self.model.getNOxFormationParameter(
                self.fuel, 'nitrogen_concentration'),
            lambda v: self.model.setNOxFormationParameter(
                self.fuel, 'nitrogen_concentration', v))
        self.lineEditKobayashi1.configure('real', min=0.0, max=1.0)
        self.lineEditKobayashi1.setNotebookModel(self.notebook)
        self.lineEditKobayashi1.bind(
            lambda: self.model.getHCNParameter(
                self.fuel, "HCN_NH3_partitionning_reaction_1"),
            lambda v: self.model.setHCNParameter(
                self.fuel, "HCN_NH3_partitionning_reaction_1", v))
        self.lineEditKobayashi2.configure('real', min=0.0, max=1.0)
        self.lineEditKobayashi2.setNotebookModel(self.notebook)
        self.lineEditKobayashi2.bind(
            lambda: self.model.getHCNParameter(
                self.fuel, "HCN_NH3_partitionning_reaction_2"),
            lambda v: self.model.setHCNParameter(
                self.fuel, "HCN_NH3_partitionning_reaction_2", v))
        self.lineEditNitrogenLowTemp.configure('real', min=0.0)
        self.lineEditNitrogenLowTemp.setNotebookModel(self.notebook)
        self.lineEditNitrogenLowTemp.bind(
            lambda: self.model.getNOxFormationParameter(
                self.fuel, "nitrogen_in_char_at_low_temperatures"),
            lambda v: self.model.setNOxFormationParameter(
                self.fuel, 'nitrogen_in_char_at_low_temperatures', v))
        self.lineEditNitrogenHighTemp.configure('real', min=0.0)
        self.lineEditNitrogenHighTemp.setNotebookModel(self.notebook)
        self.lineEditNitrogenHighTemp.bind(
            lambda: self.model.getNOxFormationParameter(
                self.fuel, "nitrogen_in_char_at_high_temperatures"),
            lambda v: self.model.setNOxFormationParameter(
                self.fuel, 'nitrogen_in_char_at_high_temperatures', v))
        self.lineEditHCNChar.configure('real', min=0.0)
        self.lineEditHCNChar.setNotebookModel(self.notebook)
        self.lineEditHCNChar.bind(
            lambda: self.model.getNOxFormationParameter(
                self.fuel, "percentage_HCN_char_combustion"),
            lambda v: self.model.setNOxFormationParameter(
                self.fuel, 'percentage_HCN_char_combustion', v))

        # Initialize widgets
        self.initializeView()

        num = self.model.getOxidantNumber()
        for index in range(0, num):
            self.modelOxidants.addItem(index + 1)

        # Update buttons
        self._updateCoalButton()
        self._updateOxidantButton()

        self.tabWidget.setCurrentIndex(self.case['current_tab'])

        self.case.undoStartGlobal()


    def _updateCoalButton(self):
        """
        control solid fuel number between 1 and 3
        """
        CoalNumber = self.model.getCoalNumber()
        self.pushButtonDeleteCoal.setEnabled(True)
        self.pushButtonAddCoal.setEnabled(True)
        if CoalNumber >= 5:
            self.pushButtonAddCoal.setDisabled(True)
        elif CoalNumber <= 1:
            self.pushButtonDeleteCoal.setDisabled(True)


    def _updateClassButton(self):
        """
        control class number between 1 and 10 for a define solid fuel
        """
        ClassNumber = self.model.getClassNumber(self.fuel)

        self.pushButtonDeleteClass.setEnabled(True)
        self.pushButtonAddClass.setEnabled(True)
        if ClassNumber >= 10:
            self.pushButtonAddClass.setDisabled(True)
        elif ClassNumber <= 1:
            self.pushButtonDeleteClass.setDisabled(True)

        diameter_type = self.model.getDiameterType(self.fuel)

        if diameter_type == 'rosin-rammler_law':
            self._updateRefusalButton()


    def _updateRefusalButton(self):
        """
        control refusal number between 1 and number of class for a define solid fuel
        """
        ClassNumber   = self.model.getClassNumber(self.fuel)
        RefusalNumber = self.model.getRefusalNumber(self.fuel)

        self.pushButtonDeleteRefusal.setEnabled(True)
        self.pushButtonAddRefusal.setEnabled(True)
        if RefusalNumber >= ClassNumber:
            self.pushButtonAddRefusal.setDisabled(True)
        elif RefusalNumber <= 1:
            self.pushButtonDeleteRefusal.setDisabled(True)


    def _updateOxidantButton(self):
        """
        control oxidant number between 1 and 3
        """
        OxidantNumber = self.model.getOxidantNumber()

        self.pushButtonAddOxidant.setEnabled(True)
        self.pushButtonDeleteOxidant.setEnabled(True)
        if OxidantNumber >= 3:
            self.pushButtonAddOxidant.setDisabled(True)
        elif OxidantNumber <= 1:
            self.pushButtonDeleteOxidant.setDisabled(True)


    def initializeKineticModel(self):
        """
        initialize view with kinetic model type choice
        """
        key = self.model.getKineticModel()
        self.modelKineticModel.setItem(str_model=key)


    def initializeDiameter(self):
        """
        initialize view with diameter type choice
        """
        self.modelClasses.deleteAll()

        key = self.model.getDiameterType(self.fuel)
        self.modelDiameter.setItem(str_model=key)

        ClassesNumber = self.model.getClassNumber(self.fuel)

        if key == 'automatic':
            self.treeViewRefusal.hide()
            self.pushButtonDeleteRefusal.hide()
            self.pushButtonAddRefusal.hide()

            for number in range(0, ClassesNumber):
                diam  = self.model.getDiameter(self.fuel, number+1)
                self.modelClasses.addItem(number + 1, diam)
        else:
            self.treeViewRefusal.show()
            self.modelRefusal.deleteAll()
            RefusalNumber = self.model.getRefusalNumber(self.fuel)

            for number in range(0, ClassesNumber):
                diam  = self.model.getMassPercent(self.fuel, number+1)
                self.modelClasses.addItem(number + 1, diam)

            for number in range(0, RefusalNumber):
                refusal = self.model.getRefusal(self.fuel, number+1)
                self.modelRefusal.addItem(number+1, refusal)
                log.debug("slotDeleteRefusal number + 1 = %i " % (number+1))
            self._updateRefusalButton()
            self.pushButtonDeleteRefusal.show()
            self.pushButtonAddRefusal.show()


    def initializeNOxView(self):
        """
        initialize NOx tabview for a define solid fuel
        """
        self.labelReburning.hide()
        self.comboBoxReburning.hide()
        self.checkBoxNOxFormationFeature.hide()
        if self.model.getNOxFormationStatus() == 'on':
            self.checkBoxNOxFormation.setChecked(True)
            self.groupBoxNOxFormation.show()
            self.checkBoxNOxFormationFeature.show()
            self.lineEditQPR.refresh()
            self.lineEditNitrogenConcentration.refresh()
            self.lineEditKobayashi1.refresh()
            self.lineEditKobayashi2.refresh()
            self.lineEditNitrogenLowTemp.refresh()
            self.lineEditNitrogenHighTemp.refresh()
            self.lineEditHCNChar.refresh()
            if self.model.getNOxFormationFeature(self.fuel) == 'on':
                self.checkBoxNOxFormationFeature.setChecked(True)
                self.labelReburning.show()
                self.comboBoxReburning.show()
                mdl = self.model.getReburning(self.fuel)
                self.modelReburning.setItem(str_model=mdl)
            else:
                self.checkBoxNOxFormationFeature.setChecked(False)

        else:
            self.groupBoxNOxFormation.hide()


    def initializeKineticsView(self):
        """
        initialize kinetic tabview for a define solid fuel
        """
        if self.model.getCO2KineticsStatus() == 'on':
            self.checkBoxCO2Kinetics.setChecked(True)
            self.groupBoxParametersCO2.show()
            self.lineEditConstCO2.refresh()
            self.lineEditEnergyCO2.refresh()

            key = self.model.getOrderOfReaction(self.fuel, "CO2")
            self.modelReactTypeCO2.setItem(str_model=key)
            if key =='1':
                self.labelUnitConstCO2.setText('kg/m<sup>2</sup>/s/atm')
            elif key =='0.5':
                self.labelUnitConstCO2.setText('kg/m<sup>2</sup>/s/atm<sup>1/2</sup>')
        else:
            self.checkBoxCO2Kinetics.setChecked(False)
            self.groupBoxParametersCO2.hide()

        if self.model.getH2OKineticsStatus() == 'on':
            self.checkBoxH2OKinetics.setChecked(True)
            self.groupBoxParametersH2O.show()
            self.lineEditConstH2O.refresh()
            self.lineEditEnergyH2O.refresh()

            key = self.model.getOrderOfReaction(self.fuel, "H2O")
            self.modelReactTypeH2O.setItem(str_model=key)
            if key =='1':
                self.labelUnitConstH2O.setText('kg/m<sup>2</sup>/s/atm')
            elif key =='0.5':
                self.labelUnitConstH2O.setText('kg/m<sup>2</sup>/s/atm<sup>1/2</sup>')
        else:
            self.checkBoxH2OKinetics.setChecked(False)
            self.groupBoxParametersH2O.hide()


    def initializeView(self):
        """
        initialize view for a define solid fuel
        """
        self.modelClasses = StandardItemModelClasses(self.model, self.fuel)
        self.treeViewClasses.setModel(self.modelClasses)
        self.treeViewClasses.resizeColumnToContents(0)
        self.treeViewClasses.resizeColumnToContents(1)

        self.initializeKineticModel()
        self.initializeDiameter()
        self.initializeKineticsView()
        self.initializeNOxView()
        self._updateClassButton()

        # General (composition)
        self.lineEditC.refresh()
        self.lineEditH.refresh()
        self.lineEditO.refresh()
        self.lineEditN.refresh()
        self.lineEditS.refresh()
        self.lineEditCCoke.refresh()
        self.lineEditHCoke.refresh()
        self.lineEditOCoke.refresh()
        self.lineEditNCoke.refresh()
        self.lineEditSCoke.refresh()
        self.lineEditPCI.refresh()
        self.lineEditCp.refresh()

        if self.model.getCoalCombustionModel() == 'homogeneous_fuel_moisture':
            if self.model.node_lagr != 'off':
                self.labelThermalCond.show()
                self.labelUnitThermalCond.show()
                self.lineEditThermalCond.show()
                self.lineEditThermalCond.refresh()
            else:
                self.labelThermalCond.hide()
                self.labelUnitThermalCond.hide()
                self.lineEditThermalCond.hide()

        self.lineEditDensity.refresh()
        self.lineEditMoisture.refresh()
        self.lineEditVolatileMatter.refresh()

        PCIChoice = self.model.getPCIChoice(self.fuel)
        self.modelPCI.setItem(str_model=PCIChoice)
        if PCIChoice == 'IGT_correlation':
            self.lineEditPCI.hide()
            self.comboBoxPCIType.hide()
            self.labelUnitPCI.hide()
        else:
            self.lineEditPCI.show()
            self.comboBoxPCIType.show()
            self.labelUnitPCI.show()
            PCIType = self.model.getPCIType(self.fuel)
            self.modelPCIType.setItem(str_model=PCIType)
            self.lineEditPCI.refresh()

        # Ashes
        self.lineEditAshesRatio.refresh()
        self.lineEditAshesEnthalpy.refresh()
        self.lineEditAshesCp.refresh()

        # Devolatilisation
        Y1Y2Choice = self.model.getY1Y2(self.fuel)
        self.modelY1Y2.setItem(str_model=Y1Y2Choice)
        if Y1Y2Choice == 'automatic_CHONS':
            self.frameY1Y2.hide()
        else:
            self.frameY1Y2.show()
        self.lineEditCoefY1.refresh()
        self.lineEditCoefY2.refresh()

        self.lineEditCoefA1.refresh()
        self.lineEditCoefA2.refresh()
        self.lineEditCoefE1.refresh()
        self.lineEditCoefE2.refresh()

        # Combustion heterogene
        self.lineEditConstO2.refresh()
        self.lineEditEnergyO2.refresh()

        key = self.model.getOrderOfReaction(self.fuel, "O2")
        self.modelReactTypeO2.setItem(str_model=key)
        if key =='1':
            self.labelUnitConstO2.setText('kg/m<sup>2</sup>/s/atm')
        elif key =='0.5':
            self.labelUnitConstO2.setText('kg/m<sup>2</sup>/s/atm<sup>1/2</sup>')

        key = self.model.getOxidantType()
        self.modelOxidantType.setItem(str_model=key)

        if self.model.getCoalCombustionModel() == 'homogeneous_fuel':
            self.lineEditMoisture.refresh()
            self.labelMoisture.setDisabled(True)
            self.lineEditMoisture.setDisabled(True)


    @Slot(int)
    def slotKineticModel(self, idx):
        """
        Change the diameter type
        """
        text = self.comboBoxKineticModel.currentText()
        key = self.modelKineticModel.dicoV2M[str(text)]
        self.model.setKineticModel(key)


    @Slot("QModelIndex")
    def slotSelectCoal(self, text=None):
        """
        Display values for the current coal selected in the view.
        """
        row = self.treeViewCoals.currentIndex().row()
        log.debug("selectCoal row = %i "%row)

        self.fuel = row + 1

        self.initializeView()


    @Slot()
    def slotCreateCoal(self):
        """ create a new coal"""
        # Init
        self.treeViewCoals.clearSelection()
        self.modelCoals.addItem()

        self.initializeView()

        # update Properties and scalars
        self.model.createCoalModelScalarsAndProperties()

        # update Buttons
        self._updateCoalButton()


    @Slot()
    def slotDeleteCoal(self):
        """ cancel a coal"""
        row = self.treeViewCoals.currentIndex().row()
        log.debug("slotDeleteCoal row = %i "%row)

        if row == -1:
            return

        number = row + 1

        self.model.deleteSolidFuel(number)

        # suppress item
        self.modelCoals.deleteItem(row)

        # First coal is selected
        row = 0
        self.fuel = row + 1

        self.initializeView()

        # Update buttons
        self._updateCoalButton()


    @Slot()
    def slotCreateClass(self):
        """Create a new class"""
        self.model.createClass(self.fuel)

        # Init
        ClassNumber = self.model.getClassNumber(self.fuel)
        diameter_type = self.model.getDiameterType(self.fuel)
        if diameter_type == 'automatic':
            diam = self.model.getDiameter(self.fuel, ClassNumber)
        elif diameter_type == 'rosin-rammler_law':
            diam = self.model.getMassPercent(self.fuel, ClassNumber)
        self.modelClasses.addItem(ClassNumber, diam)

        log.debug("slotCreateClass number + 1 = %i " % (ClassNumber))

        self.model.createClassModelScalarsAndProperties(self.fuel)

        # Update buttons
        self._updateClassButton()


    @Slot()
    def slotDeleteClass(self):
        """ cancel a class diameter"""
        row = self.treeViewClasses.currentIndex().row()
        log.debug("slotDeleteClass  number = %i " % row)
        if row == -1:
            return

        number = row + 1

        self.model.deleteClass(self.fuel, number)

        # Init
        self.initializeDiameter()

        # Update buttons
        self._updateClassButton()


    @Slot()
    def slotCreateRefusal(self):
        """Create a new refusal"""
        diameter = self.model.defaultValues()['diameter']

        self.model.createRefusal(self.fuel)

        # Init
        RefusalNumber = self.model.getRefusalNumber(self.fuel)
        refusal = self.model.getRefusal(self.fuel, RefusalNumber)
        self.modelRefusal.addItem(RefusalNumber, refusal)
        log.debug("slotCreateRefusal number + 1 = %i " % (RefusalNumber))

        # Update buttons
        self._updateRefusalButton()


    @Slot()
    def slotDeleteRefusal(self):
        """ cancel a refusal"""
        row = self.treeViewRefusal.currentIndex().row()
        log.debug("slotDeleteRefusal  number = %i " % row)
        if row == -1:
            return

        number = row + 1

        self.model.deleteRefusal(self.fuel, number)

        # Init
        self.modelRefusal.deleteAll()
        RefusalNumber = self.model.getRefusalNumber(self.fuel)
        for number in range(0, RefusalNumber):
            refusal = self.model.getRefusal(self.fuel, number+1)
            self.modelRefusal.addItem(number+1, refusal)
            log.debug("slotDeleteRefusal number + 1 = %i " % (number+1))

        # Update buttons
        self._updateRefusalButton()


    @Slot()
    def slotCreateOxidant(self):
        """Create a new oxidant"""
        self.model.createOxidant()
        num = self.model.getOxidantNumber()
        self.modelOxidants.addItem(str(num))

        log.debug("slotCreateOxidant number = %i " % num)

        # Update buttons
        self._updateOxidantButton()


    @Slot()
    def slotDeleteOxidant(self):
        """ delete an oxidant"""
        row = self.tableViewOxidants.currentIndex().row()
        log.debug("slotDeleteOxidants number = %i " % row)
        if row == -1:
            return

        number = row + 1
        self.model.deleteOxidant(number)

        self.modelOxidants.deleteAll()
        for number in range(0, self.model.getOxidantNumber()):
            self.modelOxidants.addItem(number+1)

        # Update buttons
        self._updateOxidantButton()


    @Slot(int)
    def slotPCIType(self, idx):
        """
        Change the PCI type
        """
        text = self.comboBoxPCITypeself.comboBoxPCIType
        key = self.modelPCIType.dicoV2M[str(text)]
        self.model.setPCIType(self.fuel, key)


    @Slot(int)
    def slotPCIChoice(self, idx):
        """
        Change the PCI choice
        """
        text = self.comboBoxPCIList.currentText()
        key = self.modelPCI.dicoV2M[str(text)]
        self.model.setPCIChoice(self.fuel, key)
        if key == 'IGT_correlation':
            self.lineEditPCI.hide()
            self.comboBoxPCIType.hide()
            self.labelUnitPCI.hide()
        else:
            self.lineEditPCI.show()
            self.comboBoxPCIType.show()
            self.labelUnitPCI.show()
            PCIType = self.model.getPCIType(self.fuel)
            self.modelPCIType.setItem(str_model=PCIType)
            self.lineEditPCI.refresh()


    @Slot(int)
    def slotDiameterType(self, idx):
        """
        Change the diameter type
        """
        text = self.comboBoxDiameter.currentText()
        key = self.modelDiameter.dicoV2M[str(text)]
        self.model.setDiameterType(self.fuel, key)

        self.modelClasses = StandardItemModelClasses(self.model, self.fuel)
        self.treeViewClasses.setModel(self.modelClasses)
        self.treeViewClasses.resizeColumnToContents(0)
        self.treeViewClasses.resizeColumnToContents(1)

        self.initializeDiameter()
        self._updateClassButton()


    @Slot(int)
    def slotY1Y2(self, idx):
        """
        Change the Y1Y2 type
        """
        text = self.comboBoxY1Y2.currentText()
        key = self.modelY1Y2.dicoV2M[str(text)]
        self.model.setY1Y2(self.fuel, key)
        if key == 'automatic_CHONS':
            self.frameY1Y2.hide()
        else:
            self.frameY1Y2.show()
            self.lineEditCoefY1.refresh()
            self.lineEditCoefY2.refresh()


    @Slot(int)
    def slotReactTypeO2(self, idx):
        """
        Change the order of reaction of O2
        """
        text = self.comboBoxReactO2.currentTexet()
        key = self.modelReactTypeO2.dicoV2M[str(text)]
        self.model.setOrderOfReaction(self.fuel, "O2", key)
        if text =='1':
            self.labelUnitConstO2.setText('kg/m<sup>2</sup>/s/atm')
        elif text =='0.5':
            self.labelUnitConstO2.setText('kg/m<sup>2</sup>/s/atm<sup>1/2</sup>')


    @Slot(int)
    def slotReactTypeCO2(self, idx):
        """
        Change the order of reaction for CO2
        """
        text = self.comboBoxReactCO2.currentText()
        key = self.modelReactTypeCO2.dicoV2M[str(text)]
        self.model.setOrderOfReaction(self.fuel, "CO2", key)
        if text =='1':
            self.labelUnitConstCO2.setText('kg/m<sup>2</sup>/s/atm')
        elif text =='0.5':
            self.labelUnitConstCO2.setText('kg/m<sup>2</sup>/s/atm<sup>1/2</sup>')


    @Slot(int)
    def slotReactTypeH2O(self, idx):
        """
        Change the order of reaction
        """
        text = self.comboBoxReactH2O.currentText()
        key = self.modelReactTypeH2O.dicoV2M[str(text)]
        self.model.setOrderOfReaction(self.fuel, "H2O", key)
        if text =='1':
            self.labelUnitConstH2O.setText('kg/m<sup>2</sup>/s/atm')
        elif text =='0.5':
            self.labelUnitConstH2O.setText('kg/m<sup>2</sup>/s/atm<sup>1/2</sup>')


    @Slot(int)
    def slotOxidantType(self, idx):
        """
        Change the oxidant type
        """
        text = self.comboBoxOxidant.currentText()
        key = self.modelOxidantType.dicoV2M[str(text)]
        self.model.setOxidantType(key)


    @Slot(int)
    def slotReburning(self, idx):
        """
        Change the reburning type
        """
        text = self.comboBoxReburning.currentText()
        key = self.modelReburning.dicoV2M[str(text)]
        self.model.setReburning(self.fuel, key)


    @Slot(bool)
    def slotNOxFormation(self, checked):
        """
        check box for NOx formation
        """
        status = 'off'
        if checked:
            status = 'on'
        self.model.setNOxFormationStatus(status)
        self.initializeNOxView()


    @Slot(bool)
    def slotNOxFeature(self, checked):
        """
        check box for NOx formation
        """
        status = 'off'
        if checked:
            status = 'on'
        self.model.setNOxFormationFeature(self.fuel, status)
        self.initializeNOxView()


    @Slot(bool)
    def slotCO2Kinetics(self, checked):
        """
        check box for CO2 kinetics
        """
        status = 'off'
        if checked:
            status = 'on'
        self.model.setCO2KineticsStatus(status)
        self.initializeKineticsView()


    @Slot(bool)
    def slotH2OKinetics(self, checked):
        """
        check box for H2O kinetics
        """
        status = 'off'
        if checked:
            status = 'on'
        self.model.setH2OKineticsStatus(status)
        self.initializeKineticsView()


    @Slot(int)
    def slotchanged(self, index):
        """
        Changed tab
        """
        self.case['current_tab'] = index


#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

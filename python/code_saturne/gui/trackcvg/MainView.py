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
This module defines the main application classes for the Qt GUI.

This module defines the following classes:
- MainView

    @copyright: 1998-2026 EDF S.A., France
    @author: U{EDF<mailto:saturne-support@edf.fr>}
    @license: GNU GPL v2 or later, see COPYING for details.
"""

#-------------------------------------------------------------------------------
# Standard modules
#-------------------------------------------------------------------------------

import os, sys, signal, logging

#-------------------------------------------------------------------------------
# Third-party modules
#-------------------------------------------------------------------------------

from code_saturne.gui.base.QtCore    import *
from code_saturne.gui.base.QtGui     import *
from code_saturne.gui.base.QtWidgets import *

#-------------------------------------------------------------------------------
# Application modules
#-------------------------------------------------------------------------------

from code_saturne.base import cs_info
from code_saturne.base.cs_exec_environment import \
    separate_args, update_command_single_value, assemble_args, enquote_arg

try:
    from code_saturne.gui.trackcvg.MainForm import Ui_MainForm
except:
    sys.path.insert(1, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "trackcvg"))
    from code_saturne.gui.trackcvg.MainForm import Ui_MainForm

from code_saturne.gui.base.QtPage import getexistingdirectory
from code_saturne.gui.base.QtPage import DoubleValidator, from_qvariant

import numpy

# pyqtgraph uses the Qt binding already imported by code_saturne.gui.base
try:
    import pyqtgraph
except ImportError:
    raise ImportError("code_saturne trackcvg requires the pyqtgraph Python "
                      "package (available through pip, conda-forge, and most "
                      "Linux distributions).")

from code_saturne.gui.trackcvg.TimePlotReader import RunTimePlots

import xml
from xml.dom.minidom import parse, Document

if QT_API == "PYQT6":
    from code_saturne.gui.trackcvg import resource_base_rc

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("MainView")

#-------------------------------------------------------------------------------
# item class
#-------------------------------------------------------------------------------

class item_class(object):
    '''
    custom data object
    '''
    def __init__(self, idx, name, status, subplot_id, strip_ext=True):
        nm = os.path.splitext(name)[0] if strip_ext else name
        self.index      = idx
        self.name       = nm
        self.status     = status
        self.subplot_id = subplot_id

    def __repr__(self):
        return "case : %s // status %s"\
               % (self.name, self.status)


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
        return 3


    def data(self, column, role):
        if self.item is None:
            if column == 0:
                self.header
            else:
                return None
        else:
            if column == 0 and role == Qt.ItemDataRole.DisplayRole:
                return self.item.name
            elif column == 1 and role == Qt.ItemDataRole.CheckStateRole:
                value = self.item.status
                if value == 'on':
                    return Qt.CheckState.Checked
                elif value == 'onoff':
                    return Qt.CheckState.PartiallyChecked
                else:
                    return Qt.CheckState.Unchecked
            elif column == 2 and role == Qt.ItemDataRole.DisplayRole:
                return self.item.subplot_id
        return None


    def parent(self):
        return self.parentItem


    def row(self):
        if self.parentItem:
            return self.parentItem.childItems.index(self)
        return 0


#-------------------------------------------------------------------------------
# StandarItemModelOutput class
#-------------------------------------------------------------------------------

class CaseStandardItemModel(QAbstractItemModel):

    def __init__(self, parent, lst, lstFileProbes):
        """
        """
        QAbstractItemModel.__init__(self)

        self.lst           = lst
        self.lstFileProbes = lstFileProbes

        self.noderoot = {}

        self.rootItem = TreeItem(None, "ALL", None)
        self.parents = {0 : self.rootItem}

        self.populateModel()


    def columnCount(self, parent = None):
        if parent and parent.isValid():
            return parent.internalPointer().columnCount()
        else:
            return 3


    def data(self, index, role):
        if not index.isValid():
            return None

        item = index.internalPointer()

        # ToolTips: probe coordinates
        if role == Qt.ItemDataRole.ToolTipRole:
            itm = item.item
            src = getattr(itm, "source", None)
            if src is not None and src.coords is not None \
               and itm.index < len(src.coords):
                return "x = %g, y = %g, z = %g" % tuple(src.coords[itm.index])
            return None

        # StatusTips
        if role == Qt.ItemDataRole.StatusTipRole:
            if index.column() == 0:
                return self.tr("File name")
            elif index.column() == 1:
                return self.tr("Status")
            elif index.column() == 2:
                return self.tr("Subplot")

        # Display
        if role == Qt.ItemDataRole.DisplayRole:
            return item.data(index.column(), role)
        elif role == Qt.ItemDataRole.CheckStateRole:
            return item.data(index.column(), role)

        return None


    def flags(self, index):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled

        itm = index.internalPointer()

        if itm in self.noderoot.values():
            # Category handling
            if index.column() == 0:
                return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
            elif index.column() == 1:
                return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsUserCheckable | Qt.ItemFlag.ItemIsAutoTristate
            elif index.column() == 2:
                return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEditable
        else:
            if index.column() == 0:
                return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
            elif index.column() == 1:
                return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsUserCheckable
            elif index.column() == 2:
                return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEditable


    def headerData(self, section, orientation, role):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            if section == 0:
                return self.tr("File name")
            elif section == 1:
                return self.tr("Status")
            elif section == 2:
                return self.tr("Subplot")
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
        if not parent.isValid():
            p_Item = self.rootItem
        else:
            p_Item = parent.internalPointer()
        return p_Item.childCount()


    def populateModel(self):
        idx = 0
        for (name, name_long, status, subplot_id, probes_number) in self.lst:
            item = item_class(idx, name, status, subplot_id)
            newparent = TreeItem(item, name, self.rootItem)
            self.rootItem.appendChild(newparent)
            self.noderoot[name] = newparent
            idx = idx + 1

        # create subnodes
        for (name, name_long, status, subplot_id, probes_number) in self.lst:
            ll = []
            for itm in self.lstFileProbes[name]:  # first column is time or iteration
                parentItem = self.noderoot[name]
                nameItem = itm.name
                newItem = TreeItem(itm, nameItem, parentItem)
                parentItem.appendChild(newItem)


    def setData(self, index, value, role=None):
        item = index.internalPointer()

        if index.column() == 1:
            v = int(value)
            if v == Qt.CheckState.Checked or v == 2:
                item.item.status = "on"
            else:
                item.item.status = "off"
            if item in self.noderoot.values():
                (name, name_long, status,
                 subplot_id, probes_number) = self.lst[index.row()]
                self.lst[index.row()] = (name, name_long, item.item.status,
                                         subplot_id, probes_number)
                for it in self.lstFileProbes[name]:
                    it.status = item.item.status
            else:
                size = len(item.parentItem.childItems)
                active = 0
                for itm in item.parentItem.childItems:
                    if itm.item.status == "on":
                        active = active + 1
                if active == 0:
                    item.parentItem.item.status = "off"
                elif active == size:
                    item.parentItem.item.status = "on"
                else:
                    item.parentItem.item.status = "onoff"
                # update self.lst
                idx = 0
                for (name, name_long, status, subplot_id, probes_number) in self.lst:
                    nm, ext = os.path.splitext(name)
                    if nm == item.parentItem.item.name:
                        self.lst[idx] = (name, name_long,
                                         item.parentItem.item.status,
                                         subplot_id, probes_number)
                    idx = idx + 1

        elif index.column() == 2:
            v = int(value)
            item.item.subplot_id = v
            if item in self.noderoot.values():
                (name, name_long, status,
                 subplot_id, probes_number) = self.lst[index.row()]
                self.lst[index.row()] = (name, name_long, status,
                                         item.item.subplot_id, probes_number)
                for it in self.lstFileProbes[name]:
                    it.subplot_id = item.item.subplot_id
            else:
                size = len(item.parentItem.childItems)
                subplotid = item.parentItem.childItems[0]
                for itm in item.parentItem.childItems:
                    if itm.item.subplot_id != subplotid:
                        subplotid = -1
                # update self.lst
                item.parentItem.item.subplot_id = subplotid
                idx = 0
                for (name, name_long, status, subplot_id, probes_number) in self.lst:
                    nm, ext = os.path.splitext(name)
                    if nm == item.parentItem.item.name:
                        self.lst[idx] = (name, name_long, status,
                                         subplotid, probes_number)
                    idx = idx + 1

        self.emitChanged(index)

        return True


    def emitChanged(self, index):
        """
        Signal the change of a check box or plot number: the file row and all
        its curves may have changed.
        """
        file_index = index.parent() if index.parent().isValid() else index
        file_index = self.index(file_index.row(), 0, QModelIndex())
        last = self.columnCount() - 1
        self.dataChanged.emit(file_index,
                              self.index(file_index.row(), last, QModelIndex()))
        n = self.rowCount(file_index)
        if n > 0:
            self.dataChanged.emit(self.index(0, 0, file_index),
                                  self.index(n - 1, last, file_index))


#-------------------------------------------------------------------------------
# manage figures
#-------------------------------------------------------------------------------

# Curve colors, in a fixed order (validated for color vision deficiencies on
# a white background); further curves use evenly spaced hues.
_CURVE_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac",
                 "#008a17", "#6a4ce2", "#ec4647"]


def _curve_color(i):
    if i < len(_CURVE_COLORS):
        return _CURVE_COLORS[i]
    return pyqtgraph.intColor(i, hues=13)


class TimePlotCanvas(QWidget):
    """
    Plots of the time plot curves, drawn with pyqtgraph.

    Curves are created once and their data replaced when new rows arrive;
    each curve is reduced to the resolution of the screen (peak mode, which
    keeps the minimum and maximum of each pixel column) over the visible
    range only, so that the cost of a refresh does not grow with the length
    of the run.
    """

    _LAYOUTS = {1: [(0, 0)],
                2: [(0, 0), (1, 0)],
                3: [(0, 0), (0, 1), (1, 0)],
                4: [(0, 0), (0, 1), (1, 0), (1, 1)]}

    def __init__(self, parent=None, n_plots=2):
        QWidget.__init__(self, parent)
        pyqtgraph.setConfigOptions(background="w", foreground="k")
        self.view = pyqtgraph.GraphicsLayoutWidget(self)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.view)
        self.setSizePolicy(QSizePolicy.Policy.Expanding,
                           QSizePolicy.Policy.Expanding)
        self.plots = []
        self.curves = {}       # (file key, column) -> [plot index, item, rows shown]
        self.setPlotNumber(n_plots)


    def setPlotNumber(self, n_plots):
        """
        Rebuild the grid of plots; curves are created again by the next
        call to showCurve.
        """
        self.view.clear()
        self.plots = []
        self.curves = {}
        for row, col in self._LAYOUTS[n_plots]:
            plot = self.view.addPlot(row=row, col=col)
            plot.showGrid(x=True, y=True, alpha=0.25)
            plot.addLegend(offset=(-10, 10))
            plot.trackcvg_log = False
            plot.trackcvg_x_label = None
            self.plots.append(plot)


    def plotIndex(self, plot_id):
        """
        0-based index of plot plot_id (1-based, as in the tree view).
        """
        return min(max(int(plot_id), 1), len(self.plots)) - 1


    def setPlotLog(self, plot_index, log):
        """
        Log or linear vertical scale; curves of the plot are given their
        data again by the next call to showCurve.
        """
        plot = self.plots[plot_index]
        if plot.trackcvg_log != log:
            plot.setLogMode(y=log)
            plot.trackcvg_log = log
            for entry in self.curves.values():
                if entry[0] == plot_index:
                    entry[2] = -1


    def showCurve(self, key, column, plot_id, name, color, x, y, x_label):
        """
        Show a curve in plot plot_id (1-based), creating it or moving it if
        needed, and give it new data if rows were added since last time.
        """
        plot_index = self.plotIndex(plot_id)
        plot = self.plots[plot_index]
        entry = self.curves.get((key, column))

        if entry is not None and entry[0] != plot_index:
            self.hideCurve(key, column)
            entry = None

        if entry is None:
            # antialiased curves: without it, lines are drawn as visible
            # steps, all the more on large windows
            item = pyqtgraph.PlotDataItem(name=name,
                                          pen=pyqtgraph.mkPen(color, width=1),
                                          antialias=True)
            plot.addItem(item)
            # must be set after the curves are added to be applied to them
            plot.setDownsampling(ds=True, auto=True, mode="peak")
            plot.setClipToView(True)
            entry = [plot_index, item, -1]
            self.curves[(key, column)] = entry

        if entry[2] != len(x):
            if plot.trackcvg_log:
                # zero or negative values cannot be shown on a log scale
                y = numpy.where(y > 0, y, numpy.nan)
            entry[1].setData(x, y, connect="finite")
            entry[2] = len(x)

        if plot.trackcvg_x_label != x_label:     # setting it redraws the plot
            plot.setLabel("bottom", x_label)
            plot.trackcvg_x_label = x_label


    def hideCurve(self, key, column):
        entry = self.curves.pop((key, column), None)
        if entry is not None:
            # also removes the curve from the legend
            self.plots[entry[0]].removeItem(entry[1])


    def shownCurves(self):
        return list(self.curves.keys())


#-------------------------------------------------------------------------------
# Base Main Window
#-------------------------------------------------------------------------------

def _msgbox_yes():
    try:
        return QMessageBox.StandardButton.Yes
    except AttributeError:
        return QMessageBox.Yes

def _msgbox_no():
    try:
        return QMessageBox.StandardButton.No
    except AttributeError:
        return QMessageBox.No

def _msgbox_yes_no():
    return _msgbox_yes() | _msgbox_no()


class MainView(object):
    """
    Abstract class
    """
    NextId = 1
    Instances = set()

    def __new__(cls, cmd_package = None, cmd_case = ""):
        """
        Factory
        """
        return MainViewSaturne.__new__(MainViewSaturne, cmd_package, cmd_case)


    @staticmethod
    def updateInstances(qobj):
        """
        Overwrites the Instances set with a set that contains only those
        window instances that are still alive.
        """
        MainView.Instances = set([window for window \
                in MainView.Instances if isAlive(window)])


    def ui_initialize(self):
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        MainView.Instances.add(self)

        iconpath = os.path.split(os.path.dirname(os.path.abspath(__file__)))[0]
        iconpath = os.path.join(iconpath, "base", "logo_salome_cfd.png")
        icon = QIcon(QPixmap(iconpath))
        self.setWindowIcon(icon)

        self.setWindowTitle(self.package.name + " convergence plot" + " - " + self.package.version)

        # Validator
        validator = DoubleValidator(self.lineEditTime, min=0.0)
        self.lineEditTime.setValidator(validator)

        # connections
        self.fileCloseAction.triggered.connect(self.caseClose)
        self.fileQuitAction.triggered.connect(self.fileQuit)
        self.actionSave_state.triggered.connect(self.SaveState)
        self.actionLoad_state.triggered.connect(self.LoadState)
        self.actionSave_state.setEnabled(False)
        self.actionLoad_state.setEnabled(False)

        self.displayAboutAction.triggered.connect(self.displayAbout)
        self.backgroundColorAction.triggered.connect(self.setColor)
        self.actionFont.triggered.connect(self.setFontSize)
        self.RestoreStyleDefaults.triggered.connect(self.restoreStyleDefaults)

        self.displayLicenceAction.triggered.connect(self.displayLicence)

        self.toolButtonDir.clicked.connect(self.slotOpenCase)
        self.lineEditTime.textChanged[str].connect(self.slotRefreshTime)
        self.pushButtonRefresh.clicked.connect(self.slotRefresh)

        # connection for page layout
        self.destroyed.connect(MainView.updateInstances)

        # Ctrl+C signal handler (allow to shutdown the GUI with Ctrl+C)

        signal.signal(signal.SIGINT, signal.SIG_DFL)

        self.resize(800, 700)

        # restore system settings

        settings = QSettings()

        try:
            self.restoreGeometry(settings.value("MainWindow/Geometry", QByteArray()))
            self.restoreState(settings.value("MainWindow/State", QByteArray()))
        except:
            self.restoreGeometry(settings.value("MainWindow/Geometry").toByteArray())
            self.restoreState(settings.value("MainWindow/State").toByteArray())

        app = QCoreApplication.instance()

        self.palette_default = None
        self.font_default = None

        if settings.contains("MainWindow/Color"):
            color = settings.value("MainWindow/Color",
                                   self.palette().color(QPalette.ColorRole.Window).name())
            color = QColor(color)
            if color.isValid():
                if not self.palette_default:
                    self.palette_default = QPalette().resolve(self.palette())
                self.setPalette(QPalette(color))
                app.setPalette(QPalette(color))

        if settings.contains("MainWindow/Font"):
            f = settings.value("MainWindow/Font", str(self.font()))
            if f:
                if not self.font_default:
                    self.font_default = self.font()
                font = QFont()
                if (font.fromString(str(f))):
                    self.setFont(font)
                    app.setFont(font)

        # Init
        if self.caseName is None:
            self.toolButtonDir.setStyleSheet("background-color: red")
        else:
            self.openCase(self.caseName)
        self.lineEditCase.setEnabled(False)
        self.lineEditTime.setText(str(self.timeRefresh))

        # treeViewDirectory
        self.modelCases = CaseStandardItemModel(self.parent,
                                                self.fileList,
                                                self.listFileProbes)
        self.treeViewDirectory.setModel(self.modelCases)
        self.treeViewDirectory.setAlternatingRowColors(True)
        self.treeViewDirectory.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectItems)
        self.treeViewDirectory.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.treeViewDirectory.setEditTriggers(QAbstractItemView.EditTrigger.DoubleClicked)
        self.treeViewDirectory.expandAll()
        self.treeViewDirectory.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.treeViewDirectory.setDragEnabled(False)
        self.treeViewDirectory.resizeColumnToContents(0)
        self.treeViewDirectory.resizeColumnToContents(1)
        self.treeViewDirectory.resizeColumnToContents(2)
        self.treeViewDirectory.resizeColumnToContents(3)
        self.modelCases.dataChanged.connect(self.treeViewChanged)

        self.timer.timeout.connect(self.updateView)

        self.spinBox.valueChanged[int].connect(self.updateSubplotNumber)

        # Figure management (zoom and pan with the mouse, right click for
        # the plot menu and export)
        l = QVBoxLayout(self.widget)
        self.dc = TimePlotCanvas(self.widget, n_plots=self.subplotNumber)
        l.addWidget(self.dc)

        self.statusbar.setSizeGripEnabled(False)
        self.statusbar.showMessage(self.tr("Ready"), 5000)
        self.updateView()


    def caseClose(self):
        """
        public slot

        try to quit all the current MainWindow
        """
        if self.caseName != None:
            title = self.tr("Close Case")
            msg   = self.tr("Save current state?")
            reply = QMessageBox.question(self, title, msg,
                                         _msgbox_yes_no())
            if reply == _msgbox_yes():
                self.SaveState()

        self.toolButtonDir.setStyleSheet("background-color: red")
        self.lineEditCase.setText("")
        self.caseName = None
        self.fileList = []
        self.run = None
        self.listFileProbes = {}
        self.modelCases = CaseStandardItemModel(self.parent, [], [])
        self.treeViewDirectory.setModel(self.modelCases)
        self.modelCases.dataChanged.connect(self.treeViewChanged)
        self.updateView()


    def closeEvent(self, event):
        """
        public slot

        try to quit all the current MainWindow
        """
        if self.caseName != None:
            self.caseClose()

        settings = QSettings()

        settings.setValue("MainWindow/Geometry",
                          self.saveGeometry())
        settings.setValue("MainWindow/State",
                          self.saveState())

        event.accept()


    def fileQuit(self):
        """
        Public slot.

        try to quit all window
        """
        QApplication.closeAllWindows()


    def displayManual(self, pkg, manual, reader = None):
        """
        private method

        open a manual
        """
        argv_info = ['--guide']
        argv_info.append(manual)
        cs_info.main(argv_info, pkg)


    def displayAbout(self):
        """
        public slot

        the About dialog window shows:
         - title
         - version
         - contact
        """
        msg = self.package.name + "\n"                      +\
              "version " + self.package.version + "\n\n"    +\
              "For information about this application "     +\
              "please contact:\n\n"                         +\
              self.package.bugreport + "\n\n"               +\
              "Please visit our site:\n"                    +\
              self.package.url
        QMessageBox.about(self, self.package.name + ' convergence plot', msg)


    def displayLicence(self):
        """
        public slot

        GNU GPL license dialog window
        """
        QMessageBox.about(self, self.package.name + ' convergence plot',
                          cs_info.licence_text)


    def displayConfig(self):
        """
        public slot

        configuration information window
        """
        QMessageBox.about(self, self.package.name + ' convergence plot',
                          "see config.py")


    def setColor(self):
        """
        public slot

        choose GUI color
        """
        c = self.palette().color(QPalette.ColorRole.Window)
        color = QColorDialog.getColor(c, self)
        if color.isValid():
            app = QCoreApplication.instance()
            if not self.palette_default:
                self.palette_default = QPalette().resolve(self.palette())
            app.setPalette(QPalette(color))
            settings = QSettings()
            settings.setValue("MainWindow/Color",
                              self.palette().color(QPalette.ColorRole.Window).name())


    def setFontSize(self):
        """
        public slot

        choose GUI font
        """
        font, ok = QFontDialog.getFont(self)
        log.debug("setFont -> %s" % ok)
        if ok:
            if not self.font_default:
                self.font_default = self.font()
            self.setFont(font)
            app = QCoreApplication.instance()
            app.setFont(font)
            settings = QSettings()
            settings.setValue("MainWindow/Font",
                              self.font().toString())


    def restoreStyleDefaults(self):
        """
        public slot

        Restore default style.
        """

        reply = QMessageBox.question(self, "Restore defaults","Restore default color and font ?", _msgbox_yes_no())
        if reply == _msgbox_yes():
            app = QCoreApplication.instance()
            if self.palette_default:
                app.setPalette(self.palette_default)
            if self.font_default:
                self.setFont(self.font_default)
                app.setFont(self.font_default)
            settings = QSettings()
            settings.remove("MainWindow/Color")
            settings.remove("MainWindow/Font")


    def loadDirectoryContent(self):
        """
        Find the time plot files of the run and fill the tree view
        """
        self.run = RunTimePlots(self.caseName)
        self.fileKeys = {}
        self.run.update()
        self.addNewFiles()
        self.LoadState()
        self.setTreeModel()


    def addNewFiles(self):
        """
        Add the time plot files whose header has been read and that are not
        in the file list yet: residuals shown in plot 1, probes hidden in
        plot 2. Return True if files were added.
        """
        added = False
        known = set(self.fileKeys.values())
        for key, tp in self.run.files.items():
            if key in known or not tp.names:
                continue
            fname = os.path.basename(tp.path)
            is_residual = (key == "residuals")
            status = "on" if is_residual else "off"
            plot_id = 1 if is_residual else 2
            self.fileList.append([fname, tp.path, status, plot_id,
                                  len(tp.names) + 1])
            self.listFileProbes[fname] = [item_class(i, name, status, plot_id,
                                                     strip_ext=False)
                                          for i, name in enumerate(tp.names)]
            for itm in self.listFileProbes[fname]:
                itm.source = tp          # probe coordinates for the tooltips
            self.fileKeys[fname] = key
            added = True
        return added


    def setTreeModel(self):
        self.modelCases = CaseStandardItemModel(self.parent, self.fileList, self.listFileProbes)
        self.treeViewDirectory.setModel(self.modelCases)
        self.treeViewDirectory.expandAll()
        self.treeViewDirectory.resizeColumnToContents(0)
        self.treeViewDirectory.resizeColumnToContents(1)
        self.treeViewDirectory.resizeColumnToContents(2)
        self.treeViewDirectory.resizeColumnToContents(3)
        self.modelCases.dataChanged.connect(self.treeViewChanged)


    def treeViewChanged(self, topLeft, bottomRight):
        """
        Curves selected or moved to another plot: no file is read again.
        """
        self.syncCurves()


    def openCase(self, dirName):

        self.caseName = str(dirName)
        self.toolButtonDir.setStyleSheet("background-color: green")
        self.lineEditCase.setText(self.caseName)
        self.loadDirectoryContent()

        if len(self.fileList) > 0:
            self.actionSave_state.setEnabled(True)
        else:
            self.actionSave_state.setEnabled(False)

        if os.path.exists(os.path.join(self.caseName, '.trackcvg.state')):
            self.actionLoad_state.setEnabled(True)
        else:
            self.actionLoad_state.setEnabled(False)


    def slotOpenCase(self):

        # Save previous case before switching

        if self.caseName != None:
            self.caseClose()

        # Load new case

        title = self.tr("Choose a result directory")

        path = os.getcwd()
        dataPath = os.path.join(path, "..", "RESU")
        if os.path.isdir(dataPath): path = dataPath

        dirName = getexistingdirectory(self, title, path)
        if not dirName:
            self.caseName = None
            return

        self.openCase(dirName)


    def slotRefreshTime(self, text):
        """
        Private slot.
        """
        if self.lineEditTime.validator().state == QValidator.State.Acceptable:
            time = from_qvariant(text, float)
            self.timeRefresh = time
            self.startRefreshTimer()


    def startRefreshTimer(self):
        """
        Refresh every timeRefresh seconds; 0 stops the automatic refresh.
        """
        if self.timeRefresh > 0:
            # QTimer intervals are 32-bit integers, in milliseconds
            self.timer.start(int(min(self.timeRefresh * 1000, 2**31 - 1)))
        else:
            self.timer.stop()


    def updateSubplotNumber(self, v):
        """
        Increment, decrement number of subplot
        """
        old_num = self.subplotNumber
        self.subplotNumber = int(self.spinBox.text())
        self.dc.setPlotNumber(self.subplotNumber)
        if self.subplotNumber < old_num:
            for it in self.listFileProbes:
                for itt in self.listFileProbes[it]:
                    if itt.subplot_id > self.subplotNumber:
                        itt.subplot_id = 1
                        itt.status = "off"
        self.syncCurves()
        # TODO missing update at the file level!!!!!! and NEPTUNE handling


    def updateView(self):
        """
        Read the lines appended to the time plot files since the previous
        call and update the curves.
        """
        if self.run is not None:
            self.run.update()
            if self.addNewFiles():
                self.setTreeModel()
        self.syncCurves()
        self.showReadStatus()


    def syncCurves(self):
        """
        Show the selected curves in their plots and hide the other ones.
        Only curves that received new rows are given new data.
        """
        wanted = {}
        if self.run is not None:
            for entry in self.fileList:
                key = self.fileKeys.get(entry[0])
                if key is None:
                    continue
                for itm in self.listFileProbes[entry[0]]:
                    if itm.status == "on":
                        wanted[(key, itm.index)] = itm.subplot_id

        for k in self.dc.shownCurves():
            if k not in wanted:
                self.dc.hideCurve(*k)

        # log scale for the plots showing residuals only
        content = [set() for p in self.dc.plots]
        for (key, column), plot_id in wanted.items():
            content[self.dc.plotIndex(plot_id)].add(key == "residuals")
        for i, kinds in enumerate(content):
            self.dc.setPlotLog(i, kinds == {True})

        for (key, column), plot_id in wanted.items():
            tp = self.run.files[key]
            name = tp.names[column]
            if key.startswith("probes_"):
                name = key[len("probes_"):] + " · " + name
            # a probe keeps the same color in all its plots
            self.dc.showCurve(key, column, plot_id, name, _curve_color(column),
                              tp.x, tp.values[:, column], tp.x_label)


    def showReadStatus(self):
        """
        Report the lines skipped because they did not match the header.
        """
        if self.run is None:
            return
        msgs = []
        for key, tp in self.run.files.items():
            if tp.n_rejected > 0:
                msgs.append("%s: %d (last at line %d)"
                            % (os.path.basename(tp.path), tp.n_rejected,
                               tp.last_rejected))
        if msgs:
            self.statusbar.showMessage(self.tr("Malformed lines skipped: ")
                                       + ", ".join(msgs))


    def SaveState(self):
        """
        """
        newdoc = Document()

        root = newdoc.createElement('root')
        newdoc.appendChild(root)

        newnode = newdoc.createElement('timeRefresh')
        newnode.setAttribute("value", str(self.timeRefresh))
        root.appendChild(newnode)
        newnode = newdoc.createElement('subplotNumber')
        newnode.setAttribute("value", str(self.subplotNumber))
        root.appendChild(newnode)

        for (name, fle, status, subplot_id, probes_number) in self.fileList:
            newnode = newdoc.createElement('file')
            newnode.setAttribute("name", name)
            root.appendChild(newnode)

            for itt in self.listFileProbes[name]:
                node = newdoc.createElement('probe')
                node.setAttribute("id", str(itt.index))
                node.setAttribute("name", itt.name)
                node.setAttribute("status", itt.status)
                node.setAttribute("subplot_id", str(itt.subplot_id))
                newnode.appendChild(node)

        name = os.path.join(self.caseName, '.trackcvg.state')
        ficIn= open(name, 'w')

        newdoc.writexml(ficIn,
                        indent="  ",
                        addindent="  ",
                        newl='\n')

        newdoc.unlink()
        ficIn.close()


    def LoadState(self):
        """
        """
        name = os.path.join(self.caseName, '.trackcvg.state')

        if os.path.exists(name):
            dom = parse(name)
            self.timeRefresh = float(dom.getElementsByTagName('timeRefresh')[0].getAttribute('value'))
            self.subplotNumber = int(dom.getElementsByTagName('subplotNumber')[0].getAttribute('value'))
            for i_file, entry in enumerate(self.fileList):
                name = entry[0]
                fl = None
                for node in dom.getElementsByTagName('file'):
                    if node.getAttribute('name') == name:
                        fl = node
                if fl is None:
                    continue
                nodes = fl.getElementsByTagName('probe')
                by_name = dict((nn.getAttribute('name'), nn) for nn in nodes)
                items = self.listFileProbes[name]
                for itt in items:
                    nn = by_name.get(itt.name)
                    if nn is None and len(nodes) == len(items) \
                       and nodes[itt.index].getAttribute('name') == "probe_%d" % itt.index:
                        # state saved by older versions, with generic names
                        nn = nodes[itt.index]
                    if nn is None:
                        continue
                    itt.status     = nn.getAttribute('status')
                    itt.subplot_id = int(nn.getAttribute('subplot_id'))
                # file level check box (entries may be tuples once the tree
                # view has been edited, so the entry is replaced)
                on = [itt.status == "on" for itt in items]
                if all(on):
                    status = "on"
                elif any(on):
                    status = "onoff"
                else:
                    status = "off"
                self.fileList[i_file] = [entry[0], entry[1], status,
                                         entry[3], entry[4]]
            self.lineEditTime.setText(str(self.timeRefresh))
            self.startRefreshTimer()
            self.spinBox.setValue(int(self.subplotNumber))


    def slotRefresh(self):
        """
        Ask the running solver to write its buffered logs and time plot
        values now, through the control_file read at each time step.
        """
        if not self.caseName:
            return

        # appended, so that commands not read by the solver yet are kept
        name = os.path.join(self.caseName, 'control_file')
        with open(name, 'a') as f:
            f.write('flush\n')

        self.statusbar.showMessage(self.tr("Write requested to the solver"), 5000)

        # the solver reads the request at its next time step: refresh a bit
        # later (timer owned by the window, so it dies with it)
        if getattr(self, "flushTimer", None) is None:
            self.flushTimer = QTimer(self)
            self.flushTimer.setSingleShot(True)
            self.flushTimer.timeout.connect(self.updateView)
        self.flushTimer.start(3000)


#-------------------------------------------------------------------------------
# Main Window for code_saturne
#-------------------------------------------------------------------------------

class MainViewSaturne(QMainWindow, Ui_MainForm, MainView):

    def __new__(cls, cmd_package = None, cmd_case = ""):
        return super(MainViewSaturne, cls). __new__(cls, cmd_package, cmd_case)


    def __init__(self,
                 cmd_package      = None,
                 cmd_case         = ""):
        """
        Initializes a Main Window for a new document:
          1. finish the Main Window layout
          2. connection betwenn signal and slot
          3. Ctrl+C signal handler
          4. create some instance variables
          5. restore system settings

        @type cmd_case:
        @param cmd_case:
        """
        QMainWindow.__init__(self)
        Ui_MainForm.__init__(self)

        self.setDockNestingEnabled(True)
        if QT_API in ("PYQT5"):
            self.setDockOptions(QMainWindow.AllowNestedDocks|QMainWindow.AllowTabbedDocks|QMainWindow.AnimatedDocks)
        else:
            self.setDockOptions(QMainWindow.DockOption.AllowNestedDocks|QMainWindow.DockOption.AllowTabbedDocks|QMainWindow.DockOption.AnimatedDocks)

        self.setupUi(self)

        # create some instance variables

        self.package     = cmd_package
        if cmd_case != None:
            self.caseName = os.path.abspath(cmd_case)
        else:
            self.caseName = cmd_case
        self.timeRefresh = 10.
        self.subplotNumber = 2
        self.fileList = []
        self.run = None
        self.fileKeys = {}
        self.listFileProbes = {}
        self.timer = QTimer()
        self.startRefreshTimer()

        self.ui_initialize()

        self.displayCSManualAction.triggered.connect(self.displayCSManual)
        self.displayCSTutorialAction.triggered.connect(self.displayCSTutorial)
        self.displayCSTheoryAction.triggered.connect(self.displayCSTheory)
        self.displayCSDoxygenAction.triggered.connect(self.displayCSDoxygen)

        docdir = self.package.get_dir('docdir')
        if os.path.isdir(docdir):
            liste = os.listdir(docdir)
        else:
            liste = []

        if 'user.pdf' not in liste:
            self.displayCSManualAction.setEnabled(False)
        if 'theory.pdf' not in liste:
            self.displayCSTheoryAction.setEnabled(False)
        if 'doxygen' not in liste:
            self.displayCSDoxygenAction.setEnabled(False)
        self.displayNCManualAction.setVisible(False)


    def displayCSManual(self):
        """
        public slot

        open the user manual
        """
        self.displayManual(self.package, 'user')


    def displayCSTutorial(self):
        """
        public slot

        open the tutorial for code_saturne
        """
        msg = "See " + self.package.url + " web site for tutorials."
        QMessageBox.about(self, self.package.name + ' convergence plot', msg)


    def displayCSTheory(self):
        """
        public slot

        open the theory and programmer's guide
        """
        self.displayManual(self.package, 'theory')

    def displayCSSmgr(self):
        """
        public slot

        open the studymanager guide
        """
        self.displayManual(self.package, 'studymanager')

    def displayCSDoxygen(self):
        """
        public slot

        open the quick doxygen for code_saturne
        """
        self.displayManual(self.package, 'Doxygen')


#-------------------------------------------------------------------------------

def isAlive(qobj):
    """
    return True if the object qobj exists (not in PySide)

    @param qobj: the name of the attribute
    @return: C{True} or C{False}
    """
    try:
        import sip
        sip.unwrapinstance(qobj)
    except RuntimeError:
        return False
    except Exception:
        pass
    return True

#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

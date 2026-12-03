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

import os, re, sys, signal, logging, importlib, time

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


import numpy

# pyqtgraph uses the Qt binding already imported by code_saturne.gui.base
try:
    import pyqtgraph
except ImportError:
    raise ImportError("code_saturne trackcvg requires the pyqtgraph Python "
                      "package (available through pip, conda-forge, and most "
                      "Linux distributions).")

from code_saturne.gui.trackcvg.TimePlotReader import RunTimePlots
from code_saturne.gui.trackcvg.RunInfoReader import RunInfo, STEADY, CONSTANT, ADAPTIVE, LOCAL

import xml
from xml.dom.minidom import parse, Document

if QT_API == "PYQT6":
    from code_saturne.gui.trackcvg import resource_base_rc

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("MainView")

# Names of the curves: capitalized, except short symbols such as k
_ABBREV = set(["k", "nut", "nu_tilda", "omega", "phi", "f_bar", "alpha"])


def _display_name(name):
    if name in _ABBREV or len(name) <= 2:
        return name
    return name[0].upper() + name[1:]


_COMPONENT_RE = re.compile(r"\[[XYZ]{1,2}\]$|\[\d+\]$")


def _curve_family(key):
    """
    Family of the curves of a time plot file (key without extension):
    "residuals", "field_extrema" or "probes_<quantity>", the components of
    a vector or tensor ([X], [YZ]...) being one quantity.
    """
    key = os.path.splitext(key)[0] if key.endswith((".csv", ".dat")) else key
    if key.startswith("probes_"):
        return _COMPONENT_RE.sub("", key)
    return key


def _family_title(family):
    """Name of a family of curves, as in the plot titles."""
    if family.startswith("probes_"):
        return "Probes · " + family[len("probes_"):]
    return _file_title(family)


def _compact(v):
    """
    Value with 3 significant digits and a short exponent ("-1.14e5"
    instead of "-1.14e+05"), for the narrow columns of the run card.
    """
    t = "%.3g" % v
    if "e" in t:
        mant, exp = t.split("e")
        t = "%se%d" % (mant, int(exp))
    return t


def _file_title(name):
    """
    Title of a time plot file: "Residuals" or "Probes · <quantity>".
    """
    base = os.path.splitext(os.path.basename(name))[0]
    if base.startswith("residuals"):
        return "Residuals"
    if base.startswith("probes_"):
        return "Probes · " + base[len("probes_"):]
    if base == "field_extrema":
        return "Field extrema"
    return base


# Item data roles used by the curve list delegate
_ROLE_SHOWN = int(Qt.ItemDataRole.UserRole) + 1
_ROLE_COLOR = int(Qt.ItemDataRole.UserRole) + 2
_ROLE_IS_FILE = int(Qt.ItemDataRole.UserRole) + 3
_ROLE_COORDS = int(Qt.ItemDataRole.UserRole) + 4
_ROLE_STATE = int(Qt.ItemDataRole.UserRole) + 5
_ROLE_IS_GROUP = int(Qt.ItemDataRole.UserRole) + 6

# width of the dot area at the left of the curve list rows (click to show or hide)
_DOT_AREA = 22

# Choices of the automatic refresh, in seconds (0: no automatic refresh)
_REFRESH_CHOICES = [0, 1, 2, 5, 10, 30, 60]

# Run states written by the run script (run_status.<state> files), in the
# order used by cs_case.get_case_state, with the label and color shown
_RUN_STATES = [("exceeded_time_limit", "Time limit exceeded", "#b42318", "#fdecea"),
               ("finished", "Finished", "#12407a", "#e3edfa"),
               ("saving", "Saving", "#1d7a44", "#e3f4ea"),
               ("running", "Running", "#1d7a44", "#e3f4ea"),
               ("preparing", "Preparing", "#1d7a44", "#e3f4ea"),
               ("prepared", "Prepared", "#1d7a44", "#e3f4ea"),
               ("preprocessing", "Preprocessing", "#1d7a44", "#e3f4ea"),
               ("ready", "Starting", "#1d7a44", "#e3f4ea"),
               ("interrupted", "Interrupted", "#b42318", "#fdecea"),
               ("failed", "Failed", "#b42318", "#fdecea")]

# shown when no run_status file is left: the run script removes it once the
# results of a calculation that ended normally are saved
_RUN_ENDED = ("Finished", "#12407a", "#e3edfa")


def _exec_dir(run_dir):
    """
    Directory where the solver runs: when it differs from the results
    directory (separate staging directory), the results directory holds a
    run_status.exec_dir file giving its path (as cs_case.check_exec_dir_stamp).
    """
    p = os.path.join(run_dir, "run_status.exec_dir")
    try:
        with open(p) as f:
            d = f.readline().strip()
        if os.path.isdir(d):
            return d
    except (OSError, IOError):
        pass
    return run_dir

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
        return 2


    def isFile(self):
        """True for the rows that hold curves: files and the probe group."""
        return self.childItems != [] or (self.parentItem is not None
                                         and self.parentItem.item is None)


    def isGroup(self):
        return getattr(self.item, "group", False)


    def leaves(self):
        """Curve rows under this row (itself for a curve)."""
        if not self.isFile():
            return [self]
        return [l for c in self.childItems for l in c.leaves()]


    def state(self):
        """Shown curves: "on" (all), "onoff" (some) or "off"."""
        if not self.isFile():
            return self.item.status
        on = [l.item.status == "on" for l in self.leaves()]
        return "on" if on and all(on) else ("onoff" if any(on) else "off")


    def data(self, column, role):
        """
        Column 0: name, column 1: plot number (curves) or number of curves
        shown (files).
        """
        if self.item is None or role != Qt.ItemDataRole.DisplayRole:
            return None
        if self.isFile():
            if column == 0:
                if self.isGroup():
                    return "Probes"
                title = _file_title(self.item.name)
                if self.parentItem is not None and self.parentItem.isGroup():
                    title = title[len("Probes · "):]   # quantity, under "Probes"
                return title
            elif column == 1:
                leaves = self.leaves()
                n_on = sum(1 for c in leaves if c.item.status == "on")
                return "%d/%d" % (n_on, len(leaves))
            return None
        if column == 0:
            if self.parentItem.item.name.startswith("residuals"):
                return _display_name(self.item.name)
            return self.item.name
        elif column == 1:
            return self.item.subplot_id
        return None


    def parent(self):
        return self.parentItem


    def row(self):
        if self.parentItem:
            return self.parentItem.childItems.index(self)
        return 0


def _curve_coords(item):
    """
    Coordinates of the probe of a curve item, or None.
    """
    src = getattr(item, "source", None)
    if src is not None and src.coords is not None and item.index < len(src.coords):
        return tuple(src.coords[item.index])
    return None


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
            return 2


    def data(self, index, role):
        if not index.isValid():
            return None

        item = index.internalPointer()

        if role == Qt.ItemDataRole.DisplayRole:
            return item.data(index.column(), role)

        # ToolTips
        if role == Qt.ItemDataRole.ToolTipRole:
            if item.isGroup():
                return self.tr("Probe files: unfold to choose a quantity")
            if item.isFile():
                return self.tr("%s\nClick the dot to show or hide all its curves, "
                               "right-click to choose their plot") % item.header
            if index.column() == 1:
                return self.tr("Click to choose the plot of the selected curves")
            xyz = _curve_coords(item.item)
            tip = self.tr("Click the dot to show or hide.\n"
                          "Ctrl+click or Shift+click to select several curves,\n"
                          "right-click to choose their plot.")
            if xyz is not None:
                tip = "x = %g, y = %g, z = %g\n" % xyz + tip
            return tip

        # data used by the item delegate
        if role == _ROLE_SHOWN:
            if item.isFile():
                return item.state() != "off"
            return item.item.status == "on"
        if role == _ROLE_COLOR:
            if item.isFile():
                return None
            return _curve_color(item.item.index)
        if role == _ROLE_IS_FILE:
            return item.isFile()
        if role == _ROLE_IS_GROUP:
            return item.isGroup()
        if role == _ROLE_STATE:
            return item.state()
        if role == _ROLE_COORDS:
            if item.isFile():
                return None
            xyz = _curve_coords(item.item)
            if xyz is not None:
                return "(%.2f, %.2f, %.2f)" % xyz

        return None


    def flags(self, index):
        if not index.isValid():
            return Qt.ItemFlag.ItemIsEnabled
        if index.internalPointer().isGroup():
            # the probes of different quantities are not shown all at once
            return Qt.ItemFlag.ItemIsEnabled
        return Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable


    def headerData(self, section, orientation, role):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            if section == 0:
                return self.tr("CURVES")
            elif section == 1:
                return self.tr("PLOT")
            return ""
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
        group = None
        for (name, name_long, status, subplot_id, probes_number) in self.lst:
            item = item_class(idx, name, status, subplot_id)
            parent = self.rootItem
            if item.name.startswith("probes_"):
                # probe files in one row, folded by default
                if group is None:
                    g = item_class(-1, "Probes", "off", -1)
                    g.group = True
                    group = TreeItem(g, "Probes", self.rootItem)
                    self.rootItem.appendChild(group)
                parent = group
            newparent = TreeItem(item, name, parent)
            parent.appendChild(newparent)
            self.noderoot[name] = newparent
            idx = idx + 1
        self.groupItem = group

        # create subnodes
        for (name, name_long, status, subplot_id, probes_number) in self.lst:
            for itm in self.lstFileProbes[name]:  # first column is time or iteration
                parentItem = self.noderoot[name]
                nameItem = itm.name
                newItem = TreeItem(itm, nameItem, parentItem)
                parentItem.appendChild(newItem)


    def setData(self, index, value, role=None):
        """
        CheckStateRole: shown (2, checked) or hidden (0); other roles: plot
        number. On a file row, applies to all its curves.
        """
        item = index.internalPointer()

        if role == Qt.ItemDataRole.CheckStateRole:
            v = int(value)
            if v == Qt.CheckState.Checked or v == 2:
                item.item.status = "on"
            else:
                item.item.status = "off"
            if item in self.noderoot.values():
                row = self._fileRow(item)
                (name, name_long, status, subplot_id, probes_number) = self.lst[row]
                self.lst[row] = (name, name_long, item.item.status,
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

        else:
            v = int(value)
            item.item.subplot_id = v
            if item in self.noderoot.values():
                row = self._fileRow(item)
                (name, name_long, status, subplot_id, probes_number) = self.lst[row]
                self.lst[row] = (name, name_long, status,
                                 item.item.subplot_id, probes_number)
                for it in self.lstFileProbes[name]:
                    it.subplot_id = item.item.subplot_id
            else:
                subplotid = item.parentItem.childItems[0].item.subplot_id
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


    def _fileRow(self, item):
        """Row of a file item in the file list."""
        return [e[0] for e in self.lst].index(item.header)


    def emitChanged(self, index):
        """
        Signal the change of a check box or plot number: the top-level row of
        index (file or probe group) and all the rows under it may have
        changed.
        """
        top = index
        while top.parent().isValid():
            top = top.parent()
        top = self.index(top.row(), 0, QModelIndex())
        last = self.columnCount() - 1
        self.dataChanged.emit(top, self.index(top.row(), last, QModelIndex()))
        self._emitChildren(top, last)


    def _emitChildren(self, parent, last):
        n = self.rowCount(parent)
        if n > 0:
            self.dataChanged.emit(self.index(0, 0, parent),
                                  self.index(n - 1, last, parent))
            for r in range(n):
                self._emitChildren(self.index(r, 0, parent), last)


#-------------------------------------------------------------------------------
# Drawing of the curve list
#-------------------------------------------------------------------------------

class _LeaveFilter(QObject):
    """
    Calls a function when the mouse leaves a widget.
    """
    def __init__(self, parent, callback):
        QObject.__init__(self, parent)
        self.callback = callback

    def eventFilter(self, obj, event):
        if event.type() == QEvent.Type.Leave:
            self.callback()
        return False


class _SelectAllOnClick(QObject):
    """
    A click in a read-only line edit selects all its text, unless the click
    made a selection (drag, double-click).
    """

    def eventFilter(self, obj, event):
        if event.type() == QEvent.Type.MouseButtonRelease and not obj.hasSelectedText():
            obj.selectAll()
        return False


class _PressTracker(QObject):
    """
    Keeps the position of the last mouse press in the curve list (QCursor
    positions are not reliable on all platforms, Wayland for instance).
    """
    def __init__(self, parent):
        QObject.__init__(self, parent)
        self.pos = None

    def eventFilter(self, obj, event):
        if event.type() == QEvent.Type.MouseButtonPress:
            p = event.position() if hasattr(event, "position") else event.pos()
            self.pos = QPoint(int(p.x()), int(p.y()))
        return False


class CurveDelegate(QStyledItemDelegate):
    """
    Curve list: a dot in the color of the curve (filled when the curve is
    shown) before its name, probe coordinates in a muted color, and the plot
    number in a rounded label; file rows show the number of curves shown.
    """

    def paint(self, painter, option, index):
        opt = QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        text = opt.text
        opt.text = ""
        style = opt.widget.style() if opt.widget is not None else QApplication.style()
        style.drawControl(QStyle.ControlElement.CE_ItemViewItem, opt, painter, opt.widget)

        is_file = bool(index.data(_ROLE_IS_FILE))
        shown = bool(index.data(_ROLE_SHOWN))
        pal = opt.palette
        selected = bool(opt.state & QStyle.StateFlag.State_Selected)
        fg = pal.color(QPalette.ColorRole.HighlightedText if selected
                       else QPalette.ColorRole.Text)
        muted = QColor(fg)
        muted.setAlpha(170 if selected else 120)
        r = opt.rect

        painter.save()
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        font = QFont(opt.font)

        if index.column() == 0:
            x = r.left() + 4
            if not is_file:
                color = QColor(index.data(_ROLE_COLOR))
                d = 10
                dot = QRectF(x, r.center().y() - d / 2 + 0.5, d, d)
                if shown:
                    painter.setPen(Qt.PenStyle.NoPen)
                    painter.setBrush(color)
                else:
                    painter.setPen(QPen(muted, 1.2))
                    painter.setBrush(Qt.BrushStyle.NoBrush)
                painter.drawEllipse(dot)
                x += d + 8
            else:
                # dot of a file: filled when all its curves are shown, with a
                # point when some are; none on the probe group, whose curves
                # are not shown all at once
                state = index.data(_ROLE_STATE)
                d = 10
                if not index.data(_ROLE_IS_GROUP):
                    dot = QRectF(x, r.center().y() - d / 2 + 0.5, d, d)
                    painter.setPen(QPen(fg if state != "off" else muted, 1.2))
                    painter.setBrush(fg if state == "on" else Qt.BrushStyle.NoBrush)
                    painter.drawEllipse(dot)
                    if state == "onoff":
                        painter.setPen(Qt.PenStyle.NoPen)
                        painter.setBrush(fg)
                        painter.drawEllipse(dot.adjusted(3, 3, -3, -3))
                x += d + 8
                # file rows span both columns: number of curves shown on the
                # right
                count = index.sibling(index.row(), 1).data(Qt.ItemDataRole.DisplayRole)
                painter.setPen(muted)
                painter.drawText(r.adjusted(0, 0, -8, 0),
                                 int(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignRight),
                                 str(count))
                font.setBold(True)
            painter.setFont(font)
            painter.setPen(fg if (shown or is_file) else muted)
            right = r.right() - (40 if is_file else 2)
            painter.drawText(QRect(x, r.top(), right - x, r.height()),
                             int(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft),
                             text)
            # probe coordinates, after the name, in a muted color
            coords = index.data(_ROLE_COORDS)
            if coords:
                x += QFontMetrics(font).horizontalAdvance(text) + 10
                small = QFont(font)
                small.setPointSizeF(max(font.pointSizeF() - 1, 6))
                painter.setFont(small)
                painter.setPen(muted)
                painter.drawText(QRect(x, r.top(), right - x, r.height()),
                                 int(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft),
                                 coords)

        elif index.column() == 1:
            if is_file:
                painter.setPen(muted)
                painter.drawText(r.adjusted(4, 0, -8, 0),
                                 int(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignRight),
                                 text)
            elif shown:
                # on a selected row, the selection color is the background
                accent = pal.color(QPalette.ColorRole.HighlightedText if selected
                                   else QPalette.ColorRole.Highlight)
                bg = QColor(accent)
                bg.setAlpha(60 if selected else 40)
                w, h = 26, 18
                pill = QRectF(r.right() - w - 8, r.center().y() - h / 2 + 0.5, w, h)
                painter.setPen(Qt.PenStyle.NoPen)
                painter.setBrush(bg)
                painter.drawRoundedRect(pill, h / 2, h / 2)
                font.setBold(True)
                painter.setFont(font)
                painter.setPen(accent)
                painter.drawText(pill, int(Qt.AlignmentFlag.AlignCenter), text)

        painter.restore()


    def sizeHint(self, option, index):
        size = QStyledItemDelegate.sizeHint(self, option, index)
        size.setHeight(max(size.height(), 26))
        if index.column() == 0:
            size.setWidth(size.width() + 22)
        return size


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
    return pyqtgraph.intColor(i, hues=13).name()


# Plot colors (white cards)
_PLOT_COLORS = dict(card="#ffffff", border="#e5e7eb", text="#1f2937",
                    muted="#6b7280", axis="#9ca3af", axis_text="#374151",
                    grid=0.45)

# width of the curves, in pixels
_CURVE_WIDTH = 1.75

# fraction of the rows ignored by the robust vertical scale
_TRANSIENT = 0.05


class _ValueAxis(pyqtgraph.AxisItem):
    """
    Vertical axis: on log scales, only 1, 2 and 5 times powers of ten are
    labelled (the other sub-decades keep their grid lines), as the labels of
    all sub-decades overlap near the top of each decade.
    """
    def logTickStrings(self, values, scale, spacing):
        strings = pyqtgraph.AxisItem.logTickStrings(self, values, scale, spacing)
        keep = []
        for v in values:
            m = 10 ** (v - numpy.floor(v))          # mantissa, 1 to 10
            keep.append(any(abs(m - k) < 0.01 * k for k in (1, 2, 5, 10)))
        if not any(keep):                           # very small range
            return strings
        return [st if k else "" for st, k in zip(strings, keep)]


class TimePlotCanvas(QWidget):
    """
    Plots of the time plot curves, drawn with pyqtgraph, one card per plot.

    Curves are created once and their data replaced when new rows arrive;
    each curve is reduced to the resolution of the screen (peak mode, which
    keeps the minimum and maximum of each pixel column) over the visible
    range only, so that the cost of a refresh does not grow with the length
    of the run.

    Plots of residuals use a log scale. Other plots use a linear scale framed
    without the first rows of the run (robust scale), so that the initial
    transient does not flatten the rest; a double click shows all the values,
    another one comes back to the robust scale.
    """

    _LAYOUTS = {1: [(0, 0)],
                2: [(0, 0), (1, 0)],
                3: [(0, 0), (0, 1), (1, 0)],
                4: [(0, 0), (0, 1), (1, 0), (1, 1)]}

    def __init__(self, parent=None, n_plots=2):
        QWidget.__init__(self, parent)
        self.colors = _PLOT_COLORS
        c = self.colors
        # accent of the selectors, darker or lighter with the card color
        self.accent = "#4c9be8" if QColor(c["card"]).lightness() < 128 else "#1a66c2"
        self.setObjectName("trackcvgCanvas")
        self.setStyleSheet("QFrame#trackcvgCard { background-color: %s; "
                           "border: 1px solid %s; border-radius: 8px; }"
                           "QFrame#trackcvgCard QLabel { background: transparent; "
                           "border: none; }" % (c["card"], c["border"]))
        self.grid = QGridLayout(self)
        self.grid.setContentsMargins(0, 0, 0, 0)
        self.grid.setSpacing(10)
        self.setSizePolicy(QSizePolicy.Policy.Expanding,
                           QSizePolicy.Policy.Expanding)
        self.cards = []
        self.plots = []
        self.curves = {}       # (file key, column) -> [plot index, item, rows shown, y, x]
        self.proxies = []      # rate limiters of the mouse moves (hover)
        self.hoverEnabled = True
        rect = QSettings().value("Plots/RectangleZoom", False)
        self.rectZoom = str(rect).lower() in ("true", "1")
        self.exportDir = None   # default directory of the exports
        # field extrema shown in each plot: "min", "max" or "both", and the
        # function called when it is changed
        self.extremaModes = {}
        self.extremaChanged = None
        self.setPlotNumber(n_plots)


    def setPlotNumber(self, n_plots):
        """
        Rebuild the grid of plots; curves are created again by the next
        call to showCurve.
        """
        for card in self.cards:
            self.grid.removeWidget(card)
            card.hide()                 # deleted later, by the event loop
            card.deleteLater()
        self.cards = []
        self.plots = []
        self.curves = {}
        self.proxies = []
        for i in range(self.grid.rowCount()):
            self.grid.setRowStretch(i, 0)
        for i in range(self.grid.columnCount()):
            self.grid.setColumnStretch(i, 0)

        c = self.colors
        for i, (row, col) in enumerate(self._LAYOUTS[n_plots]):
            card = QFrame(self)
            card.setObjectName("trackcvgCard")
            layout = QVBoxLayout(card)
            layout.setContentsMargins(14, 10, 14, 8)
            layout.setSpacing(4)
            header = QHBoxLayout()
            title = QLabel(card)
            f = title.font()
            f.setBold(True)
            f.setPointSizeF(f.pointSizeF() + 1)
            title.setFont(f)
            title.setStyleSheet("color: %s;" % c["text"])
            hint = QLabel(card)
            hint.setStyleSheet("color: %s;" % c["muted"])
            header.addWidget(title)
            header.addStretch(1)
            header.addWidget(hint)
            layout.addLayout(header)
            # legend above the plot, so that it never hides the curves
            legend = QLabel(card)
            legend.setWordWrap(True)
            legend.setTextFormat(Qt.TextFormat.RichText)
            legend.setStyleSheet("color: %s;" % c["text"])
            legend.hide()
            layout.addWidget(legend)

            widget = pyqtgraph.PlotWidget(card, background=c["card"],
                                          axisItems={"left": _ValueAxis(orientation="left")})
            layout.addWidget(widget)

            # same actions as the context menu, at the bottom left
            footer = QHBoxLayout()
            footer.setSpacing(2)
            buttons = {}
            for key, text, tip, checkable in (
                    ("all", self.tr("Show all"), self.tr("Frame the plot on all its values"), False),
                    ("rect", self.tr("Zoom box"), self.tr("Drag the mouse to zoom on a rectangle "
                                                          "(otherwise, to move the view)"), True),
                    ("image", self.tr("Export image"), self.tr("Save the plot as a PNG or SVG image"), False),
                    ("data", self.tr("Export CSV"), self.tr("Save the values of the curves "
                                                            "in a CSV file"), False)):
                b = QToolButton(card)
                b.setText(text)
                b.setToolTip(tip)
                b.setAutoRaise(True)
                b.setCheckable(checkable)
                b.setStyleSheet("QToolButton { color: %s; padding: 1px 6px; }" % c["muted"])
                footer.addWidget(b)
                buttons[key] = b
            footer.addStretch(1)
            # minimum, maximum or both for the field extrema, at the bottom
            # right, shown only when the plot has some
            extrema = QWidget(card)
            ext_row = QHBoxLayout(extrema)
            ext_row.setContentsMargins(0, 0, 0, 0)
            ext_row.setSpacing(0)
            group = QButtonGroup(extrema)
            for mode, text in (("min", self.tr("Min")), ("max", self.tr("Max")),
                               ("both", self.tr("Both"))):
                b = QToolButton(extrema)
                b.setText(text)
                b.setToolTip(self.tr("Field extrema: show the minimum, the maximum or both"))
                b.setCheckable(True)
                b.setAutoRaise(True)
                b.setChecked(self.extremaModes.get(i, "both") == mode)
                b.setStyleSheet("QToolButton { color: %s; padding: 1px 6px; }"
                                "QToolButton:checked { color: %s; font-weight: 600; "
                                "background: transparent; border: none; }"
                                % (c["muted"], self.accent))
                b.toggled.connect(lambda on, i=i, mode=mode: on and self._setExtremaMode(i, mode))
                group.addButton(b)
                ext_row.addWidget(b)
            extrema.hide()
            footer.addWidget(extrema)
            layout.addLayout(footer)
            buttons["all"].clicked.connect(lambda checked=False, i=i: self.showAll(i))
            buttons["rect"].setChecked(self.rectZoom)
            buttons["rect"].toggled.connect(self.setRectZoom)
            buttons["image"].clicked.connect(lambda checked=False, i=i: self._askExport(i, "image"))
            buttons["data"].clicked.connect(lambda checked=False, i=i: self._askExport(i, "data"))
            for key in ("image", "data"):
                buttons[key].setEnabled(False)
            plot = widget.getPlotItem()
            plot.showGrid(x=True, y=True, alpha=c["grid"])
            tick_font = QFont(self.font())
            tick_font.setPointSizeF(tick_font.pointSizeF() + 1)
            for name in ("left", "bottom"):
                axis = plot.getAxis(name)
                axis.setPen(pyqtgraph.mkPen(c["axis"]))
                axis.setTextPen(pyqtgraph.mkPen(c["axis_text"]))
                if hasattr(axis, "setTickFont"):
                    axis.setTickFont(tick_font)
                else:
                    axis.setStyle(tickFont=tick_font)
                # outside ticks; major and minor ticks (and grid lines), not
                # the third level, which made the grid too dense
                axis.setStyle(tickLength=5, maxTickLevel=1)
                axis.enableAutoSIPrefix(False)    # values as written by the solver
            plot.trackcvg_label_style = {"color": c["axis_text"],
                                         "font-size": "%gpt" % tick_font.pointSizeF(),
                                         "font-weight": "600"}
            plot.trackcvg_log = False
            plot.trackcvg_x_label = None
            plot.trackcvg_y_label = None
            plot.trackcvg_scale = "robust"     # robust, all or zoomed
            plot.trackcvg_title = title
            plot.trackcvg_legend = legend
            plot.trackcvg_buttons = buttons
            plot.trackcvg_hint = hint
            plot.trackcvg_extrema = extrema
            vb = plot.getViewBox()
            vb.sigRangeChangedManually.connect(lambda *args, i=i: self._zoomed(i))
            widget.scene().sigMouseClicked.connect(lambda ev, i=i: self._clicked(i, ev))
            # pyqtgraph menu replaced by a short one (see _plotMenu), and its
            # auto-range button ("A", shown after a zoom) by Show all
            plot.setMenuEnabled(False)
            plot.hideButtons()
            vb.setMouseMode(pyqtgraph.ViewBox.RectMode if self.rectZoom
                            else pyqtgraph.ViewBox.PanMode)

            # hover: vertical line, points on the curves and their values,
            # not taken into account by the automatic ranges
            vline = pyqtgraph.InfiniteLine(angle=90, movable=False,
                                           pen=pyqtgraph.mkPen(c["muted"], width=1,
                                                               style=Qt.PenStyle.DashLine))
            points = pyqtgraph.ScatterPlotItem(size=8, pen=pyqtgraph.mkPen("w", width=1.5))
            label = pyqtgraph.TextItem(anchor=(0, 0), border=pyqtgraph.mkPen(c["border"]),
                                       fill=pyqtgraph.mkBrush(255, 255, 255, 235))
            # added to the view box, not to the plot: the plot would take the
            # points for a curve (downsampling, log mapping)
            for it in (vline, points, label):
                plot.getViewBox().addItem(it, ignoreBounds=True)
                it.setZValue(1000)
                it.hide()
            plot.trackcvg_hover = (vline, points, label)
            self.proxies.append(pyqtgraph.SignalProxy(widget.scene().sigMouseMoved, rateLimit=60,
                                                      slot=lambda evt, i=i: self._hover(i, evt[0])))
            widget.viewport().installEventFilter(_LeaveFilter(widget, lambda i=i: self._hideHover(i)))

            self.grid.addWidget(card, row, col)
            self.grid.setRowStretch(row, 1)
            self.grid.setColumnStretch(col, 1)
            self.cards.append(card)
            self.plots.append(plot)
            self._updateHint(i)


    def _setExtremaMode(self, i, mode):
        if self.extremaModes.get(i, "both") != mode:
            self.extremaModes[i] = mode
            if self.extremaChanged is not None:
                self.extremaChanged()


    def extremaMode(self, plot_index):
        return self.extremaModes.get(plot_index, "both")


    def setExtremaSelectorVisible(self, plot_index, visible):
        self.plots[plot_index].trackcvg_extrema.setVisible(visible)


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
            plot.trackcvg_scale = "all" if log else "robust"
            plot.enableAutoRange()
            for entry in self.curves.values():
                if entry[0] == plot_index:
                    entry[2] = -1
            self._updateHint(plot_index)


    def setPlotTitle(self, plot_index, title, y_label):
        plot = self.plots[plot_index]
        plot.trackcvg_title.setText(title)
        if plot.trackcvg_y_label != y_label:
            plot.setLabel("left", y_label, **plot.trackcvg_label_style)
            plot.trackcvg_y_label = y_label


    def showCurve(self, key, column, plot_id, name, color, x, y, x_label, dashed=False):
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
            item = pyqtgraph.PlotDataItem(name=name, antialias=True)
            plot.addItem(item)
            # must be set after the curves are added to be applied to them
            plot.setDownsampling(ds=True, auto=True, mode="peak")
            plot.setClipToView(True)
            entry = [plot_index, item, -1, None, None, None]
            self.curves[(key, column)] = entry

        style = Qt.PenStyle.DashLine if dashed else Qt.PenStyle.SolidLine
        pen = entry[1].opts["pen"]
        if not isinstance(pen, QPen) or pen.style() != style or entry[2] < 0:
            entry[1].setPen(pyqtgraph.mkPen(color, width=_CURVE_WIDTH, style=style))
            self._updateLegend(plot_index)

        if entry[2] != len(x) or entry[5] != x_label:
            y_shown = y
            if plot.trackcvg_log:
                # zero or negative values cannot be shown on a log scale
                y_shown = numpy.where(y > 0, y, numpy.nan)
            entry[1].setData(x, y_shown, connect="finite")
            entry[2] = len(x)
            entry[3] = y        # values as read, for the hover and the export
            entry[4] = x
            entry[5] = x_label  # abscissa changed: new data even without new rows

        if plot.trackcvg_x_label != x_label:     # setting it redraws the plot
            plot.setLabel("bottom", x_label, **plot.trackcvg_label_style)
            plot.trackcvg_x_label = x_label


    def _updateLegend(self, plot_index):
        """
        Legend of a plot, in the order of the files and columns: a dot in the
        color of each curve and its name, wrapped on several lines if needed.
        """
        entries = []
        for k in sorted(k for k, e in self.curves.items() if e[0] == plot_index):
            item = self.curves[k][1]
            color = item.opts["pen"].color().name()
            name = item.name().replace("&", "&amp;").replace("<", "&lt;").replace(" ", "&nbsp;")
            entries.append("<span style='color:%s'>&#9679;</span>&nbsp;%s" % (color, name))
        legend = self.plots[plot_index].trackcvg_legend
        # breakable spaces only between entries
        legend.setText(" &nbsp;&nbsp; ".join(entries))
        legend.setVisible(bool(entries))
        buttons = self.plots[plot_index].trackcvg_buttons
        for key in ("image", "data"):
            buttons[key].setEnabled(bool(entries))


    def hideCurve(self, key, column):
        entry = self.curves.pop((key, column), None)
        if entry is not None:
            self.plots[entry[0]].removeItem(entry[1])
            self._updateLegend(entry[0])


    def shownCurves(self):
        return list(self.curves.keys())


    def applyScales(self):
        """
        Frame the plots in robust mode on their values, ignoring the first
        rows of each curve (the last ones are always included).
        """
        for i, plot in enumerate(self.plots):
            if plot.trackcvg_log or plot.trackcvg_scale != "robust":
                continue
            vals = []
            for entry in self.curves.values():
                y = entry[3]
                if entry[0] == i and y is not None and len(y) > 0:
                    vals.append(y[int(len(y) * _TRANSIENT):])
            if not vals:
                continue
            vals = numpy.concatenate(vals)
            vals = vals[numpy.isfinite(vals)]
            if vals.size == 0:
                continue
            lo, hi = float(vals.min()), float(vals.max())
            pad = 0.08 * (hi - lo) if hi > lo else max(abs(hi), 1.0) * 0.05
            plot.getViewBox().enableAutoRange(x=True)
            plot.setYRange(lo - pad, hi + pad, padding=0)


    def _hover(self, i, pos):
        """
        Values of the curves of plot i at the abscissa of the mouse.
        """
        if i >= len(self.plots):
            return
        plot = self.plots[i]
        vb = plot.getViewBox()
        if not self.hoverEnabled or not vb.sceneBoundingRect().contains(pos):
            self._hideHover(i)
            return
        xm = vb.mapSceneToView(pos).x()
        log = plot.trackcvg_log
        rows, spots, x_shown = [], [], None
        for k in sorted(k for k, e in self.curves.items() if e[0] == i):
            e = self.curves[k]
            x, y = e[4], e[3]
            if x is None or len(x) == 0:
                continue
            j = int(numpy.searchsorted(x, xm))
            j = min(max(j, 0), len(x) - 1)
            if j > 0 and abs(x[j - 1] - xm) < abs(x[j] - xm):
                j -= 1
            if x_shown is None:
                x_shown = x[j]
            if not numpy.isfinite(y[j]) or (log and y[j] <= 0):
                continue
            color = e[1].opts["pen"].color().name()
            rows.append((e[1].name(), color, y[j]))
            spots.append({"pos": (x[j], numpy.log10(y[j]) if log else y[j]),
                          "brush": pyqtgraph.mkBrush(color)})
        if not rows:
            self._hideHover(i)
            return
        vline, points, label = plot.trackcvg_hover
        vline.setPos(x_shown)
        points.setData(spots)
        if plot.trackcvg_x_label == "Iteration":
            head = "Iteration %d" % x_shown
        elif plot.trackcvg_x_label == "Pseudo-time":
            head = "Pseudo-time %.6g" % x_shown
        else:
            head = "t = %.6g s" % x_shown
        c = self.colors
        lines = ["<span style='color:%s'>%s</span>" % (c["muted"], head)]
        for name, color, v in rows:
            lines.append("<span style='color:%s'>&#9679;</span> "
                         "<span style='color:%s'>%s&nbsp;&nbsp;<b>%.6g</b></span>"
                         % (color, c["text"], name, v))
        label.setHtml("<div style='font-size:9pt; line-height:130%%'>%s</div>"
                      % "<br>".join(lines))
        (x0, x1), (y0, y1) = vb.viewRange()
        # on the side of the line with more room
        label.setAnchor((0, 0) if x_shown < 0.5 * (x0 + x1) else (1, 0))
        label.setPos(x_shown, y1)
        for it in (vline, points, label):
            it.show()


    def setHoverEnabled(self, enabled):
        """
        Show or not the values of the curves under the mouse.
        """
        self.hoverEnabled = bool(enabled)
        if not self.hoverEnabled:
            for i in range(len(self.plots)):
                self._hideHover(i)


    def _hideHover(self, i):
        if i < len(self.plots):
            for it in self.plots[i].trackcvg_hover:
                it.hide()


    def _plotMenu(self, i):
        """
        Context menu of plot i.
        """
        menu = QMenu(self)
        act = menu.addAction(self.tr("Show all"))
        act.triggered.connect(lambda checked=False, i=i: self.showAll(i))
        act = menu.addAction(self.tr("Zoom with a rectangle"))
        act.setCheckable(True)
        act.setChecked(self.rectZoom)
        act.toggled.connect(self.setRectZoom)
        menu.addSeparator()
        act = menu.addAction(self.tr("Export image..."))
        act.triggered.connect(lambda checked=False, i=i: self._askExport(i, "image"))
        act = menu.addAction(self.tr("Export data (CSV)..."))
        act.triggered.connect(lambda checked=False, i=i: self._askExport(i, "data"))
        empty = not [k for k, e in self.curves.items() if e[0] == i]
        for a in menu.actions()[-2:]:
            a.setEnabled(not empty)
        return menu


    def showAll(self, i):
        """
        Frame plot i on all its values.
        """
        plot = self.plots[i]
        plot.trackcvg_scale = "all"
        plot.enableAutoRange()
        self._updateHint(i)


    def setRectZoom(self, enabled):
        """
        Mouse drag: zoom on a rectangle (True) or pan (False), for all plots;
        kept in the preferences.
        """
        self.rectZoom = bool(enabled)
        mode = pyqtgraph.ViewBox.RectMode if self.rectZoom else pyqtgraph.ViewBox.PanMode
        for plot in self.plots:
            plot.getViewBox().setMouseMode(mode)
            b = plot.trackcvg_buttons["rect"]
            b.blockSignals(True)
            b.setChecked(self.rectZoom)
            b.blockSignals(False)
        QSettings().setValue("Plots/RectangleZoom", self.rectZoom)


    def _askExport(self, i, kind):
        title = self.plots[i].trackcvg_title.text() or "plot"
        base = re.sub(r"[^\w\[\]\-.]+", "_", title).strip("_")
        d = self.exportDir or os.getcwd()
        if kind == "image":
            filters = self.tr("PNG image (*.png);;SVG image (*.svg)")
            path = os.path.join(d, base + ".png")
        else:
            filters = self.tr("CSV file (*.csv)")
            path = os.path.join(d, base + ".csv")
        path, selected = QFileDialog.getSaveFileName(self, self.tr("Export"), path, filters)
        if not path:
            return
        if kind == "image":
            if not os.path.splitext(path)[1]:
                path += ".svg" if "svg" in str(selected).lower() else ".png"
            self.exportImage(i, path)
        else:
            if not os.path.splitext(path)[1]:
                path += ".csv"
            self.exportData(i, path)


    def exportImage(self, i, path):
        """
        Image of the card of plot i (title, legend and plot): PNG, or SVG
        (vector drawing) for a .svg file name.
        """
        card = self.cards[i]
        # the hint about the mouse is of no use in an image
        hint = self.plots[i].trackcvg_hint
        hint_text = hint.text()
        hint.setText("")
        try:
            self._renderCard(card, i, path)
        finally:
            hint.setText(hint_text)


    def _renderCard(self, card, i, path):
        # title, legend and plot: the buttons below are left out
        bottom = self.plots[i].trackcvg_buttons["all"].geometry().top() - 2
        area = QRect(0, 0, card.width(), max(bottom, 1))
        if path.lower().endswith(".svg"):
            api = {"PYQT5": "PyQt5", "PYQT6": "PyQt6", "PYSIDE6": "PySide6"}.get(QT_API)
            QtSvg = importlib.import_module(api + ".QtSvg")
            gen = QtSvg.QSvgGenerator()
            gen.setFileName(path)
            gen.setSize(area.size())
            gen.setViewBox(area)
            gen.setTitle(self.plots[i].trackcvg_title.text())
            painter = QPainter(gen)
            # offset required by PySide6
            card.render(painter, QPoint(0, 0), QRegion(area))
            painter.end()
        else:
            card.grab(area).save(path)


    def exportData(self, i, path):
        """
        Values of the curves of plot i, as read (not reduced to the screen):
        one column per curve when they share their abscissa, otherwise one
        line per value (curve, abscissa, value).
        """
        keys = sorted(k for k, e in self.curves.items() if e[0] == i)
        if not keys:
            return
        plot = self.plots[i]
        x_label = plot.trackcvg_x_label or "x"
        names = [self.curves[k][1].name() for k in keys]
        xs = [self.curves[k][4] for k in keys]
        ys = [self.curves[k][3] for k in keys]
        quote = lambda n: '"%s"' % n.replace('"', "'") if ("," in n or '"' in n) else n
        with open(path, "w") as f:
            if all(len(x) == len(xs[0]) and numpy.array_equal(x, xs[0]) for x in xs):
                f.write(", ".join([quote(x_label)] + [quote(n) for n in names]) + "\n")
                numpy.savetxt(f, numpy.column_stack([xs[0]] + ys), fmt="%.8g",
                              delimiter=", ")
            else:
                f.write("curve, %s, value\n" % quote(x_label))
                for n, x, y in zip(names, xs, ys):
                    for a, b in zip(x, y):
                        f.write("%s, %.8g, %.8g\n" % (quote(n), a, b))


    def _zoomed(self, i):
        self.plots[i].trackcvg_scale = "zoomed"
        self._updateHint(i)


    def _clicked(self, i, ev):
        if ev.button() == Qt.MouseButton.RightButton:
            ev.accept()
            p = ev.screenPos()
            menu = self._plotMenu(i)
            gpos = QPoint(int(p.x()), int(p.y()))
            menu.exec(gpos) if hasattr(menu, "exec") else menu.exec_(gpos)
            return
        if not ev.double():
            return
        plot = self.plots[i]
        if plot.trackcvg_scale == "robust" or plot.trackcvg_log:
            plot.trackcvg_scale = "all"
            plot.enableAutoRange()
        else:
            plot.trackcvg_scale = "robust"
            self.applyScales()
        self._updateHint(i)


    def _updateHint(self, i):
        plot = self.plots[i]
        if plot.trackcvg_scale == "zoomed":
            text = "Zoomed · double-click to reset"
        elif plot.trackcvg_log:
            text = ""
        elif plot.trackcvg_scale == "robust":
            text = "Initial transient clipped · double-click to show all"
        else:
            text = "All values · double-click to clip the initial transient"
        plot.trackcvg_hint.setText(text)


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

def _msgbox_cancel():
    try:
        return QMessageBox.StandardButton.Cancel
    except AttributeError:
        return QMessageBox.Cancel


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

        # refresh and number of plots choices
        self.comboBoxRefresh.blockSignals(True)
        for t in _REFRESH_CHOICES:
            self.comboBoxRefresh.addItem(self._refreshLabel(t), t)
        self.comboBoxRefresh.blockSignals(False)
        self.setRefreshChoice(self.timeRefresh)
        self.comboBoxPlots.blockSignals(True)
        for n in range(1, 5):
            self.comboBoxPlots.addItem(str(n))
        self.comboBoxPlots.setCurrentIndex(self.subplotNumber - 1)
        self.comboBoxPlots.blockSignals(False)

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
        self.comboBoxRefresh.currentIndexChanged[int].connect(self.slotRefreshChoice)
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

        # curve list: click on a curve to show or hide it, on its plot
        # number to move it
        tv = self.treeViewDirectory
        tv.setItemDelegate(CurveDelegate(tv))
        tv.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        tv.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        tv.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        tv.customContextMenuRequested.connect(self.slotCurveMenu)
        self.pressTracker = _PressTracker(tv)
        tv.viewport().installEventFilter(self.pressTracker)
        tv.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        tv.setMouseTracking(True)
        tv.setUniformRowHeights(True)
        tv.setDragEnabled(False)
        tv.clicked.connect(self.slotCurveClicked)
        self.splitter.setStretchFactor(0, 0)
        self.splitter.setStretchFactor(1, 1)
        self.splitter.setSizes([400, 1000])

        # Init
        self.labelStatus.setVisible(False)
        if self.caseName is not None:
            self.openCase(self.caseName)

        self.setTreeModel()

        self.timer.timeout.connect(self.slotTimer)

        self.comboBoxPlots.currentIndexChanged[int].connect(self.updateSubplotNumber)

        # Figure management (zoom and pan with the mouse, right click for
        # the plot menu and export)
        l = QVBoxLayout(self.widget)
        # space between the plots and the cards on both sides
        l.setContentsMargins(12, 0, 12, 0)
        self.dc = TimePlotCanvas(self.widget, n_plots=self.subplotNumber)
        self.dc.exportDir = self.caseName
        self.dc.extremaChanged = self.syncCurves
        l.addWidget(self.dc)
        self.curveListCard()
        self.toolbarBand()
        self.runCard()

        # values of the curves under the mouse, as last chosen
        show_values = settings.value("MainWindow/ShowValues", True)
        show_values = str(show_values).lower() not in ("false", "0")
        self.checkBoxHover.setChecked(show_values)
        self.dc.setHoverEnabled(show_values)
        self.checkBoxHover.toggled.connect(self.slotShowValues)

        self.statusbar.setSizeGripEnabled(False)
        self.statusbar.showMessage(self.tr("Ready"), 5000)
        self.updateView()


    def curveListCard(self):
        """
        Curve list in a card like the plots (background, border, rounded
        corners); its header has the background of the card.
        """
        c = self.dc.colors
        tv = self.treeViewDirectory
        sizes = self.splitter.sizes()
        card = QFrame(self.splitter)
        card.setObjectName("trackcvgCurveCard")
        layout = QVBoxLayout(card)
        layout.setContentsMargins(6, 6, 6, 6)
        self.splitter.insertWidget(0, card)
        layout.addWidget(tv)                    # moved from the splitter
        card.setMinimumWidth(tv.minimumWidth() + 12)
        card.setStyleSheet(
            "QFrame#trackcvgCurveCard { background-color: %(card)s; "
            "border: 1px solid %(border)s; border-radius: 8px; }"
            "QTreeView { background-color: %(card)s; border: none; }"
            "QHeaderView::section { background-color: %(card)s; color: %(muted)s; "
            "border: none; border-bottom: 1px solid %(border)s; padding: 4px 6px; "
            "}" % c)
        self.splitter.setStretchFactor(0, 0)
        self.splitter.setStretchFactor(1, 1)
        self.splitter.setSizes(sizes)


    def toolbarBand(self):
        """
        Run, refresh and solver controls in the band of the toolbar
        buttons, on a line under them, with a gap between this band and the
        curve list and plots.
        """
        tb = self.frameToolbar
        row = self.horizontalLayoutToolbar
        # run directory: all the free width of the row, the whole path
        # selected by a click (to copy it)
        le = self.lineEditCase
        le.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        row.setStretchFactor(le, 1)
        self.selectAllFilter = _SelectAllOnClick(le)
        le.installEventFilter(self.selectAllFilter)
        # actions on the running solver, at the end of the row
        # Refresh now goes with Refresh every: a gap before Plots
        row.insertSpacing(row.indexOf(self.pushButtonRefresh) + 1, 12)
        sep = QFrame(tb)
        sep.setFrameShape(QFrame.Shape.VLine)
        sep.setFrameShadow(QFrame.Shadow.Sunken)
        row.addSpacing(4)
        row.addWidget(sep)
        row.addSpacing(4)
        self.pushButtonWriteResults = QPushButton(self.tr("Write results now"), tb)
        self.pushButtonWriteResults.setToolTip(
            self.tr("Ask the running solver to write the outputs of all its writers "
                    "(fields, probes...) at the current time step"))
        self.pushButtonWriteResults.clicked.connect(self.slotWriteResults)
        row.addWidget(self.pushButtonWriteResults)
        self.pushButtonStop = QPushButton(self.tr("Stop run"), tb)
        self.pushButtonStop.setObjectName("trackcvgStopButton")
        self.pushButtonStop.setToolTip(
            self.tr("Stop the run at the current time step: a checkpoint and the "
                    "final outputs are written, the run can be continued from it"))
        self.pushButtonStop.setStyleSheet("QPushButton#trackcvgStopButton:enabled "
                                          "{ color: #b42318; }")
        self.pushButtonStop.clicked.connect(self.slotStopRun)
        row.addWidget(self.pushButtonStop)
        for b in (self.pushButtonWriteResults, self.pushButtonStop):
            b.setEnabled(False)          # while the run is running only
        self.verticalLayoutMain.removeWidget(tb)
        tb.setStyleSheet("QFrame#frameToolbar { background: transparent; border: none; }")
        tb.layout().setContentsMargins(4, 2, 8, 6)
        tb.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        bar = self.toolBar_4
        self.insertToolBarBreak(bar)
        bar.addWidget(tb)
        # one band: no line between the buttons and the controls (with the
        # native style, both rows drawn alike)
        if QApplication.instance().styleSheet():
            self.toolBar.setStyleSheet("QToolBar { border-bottom: none; }")
        else:
            for t in (self.toolBar, bar):
                t.setStyleSheet("QToolBar { border: none; }")
        # the controls must stay: no hiding or moving of these toolbars
        for t in (self.toolBar, bar):
            t.setMovable(False)
            t.toggleViewAction().setVisible(False)
        main = self.verticalLayoutMain
        main.setContentsMargins(12, 12, 12, 12)
        main.setSpacing(0)


    def runCard(self):
        """
        Run monitor on the right of the plots: state, progress, run
        information and solver warnings (see RunInfoReader).
        """
        c = self.dc.colors
        dark = QColor(c["card"]).lightness() < 128
        self.runColors = dict(c, accent="#4c9be8" if dark else "#1a66c2",
                              warn_fg="#f2c66d" if dark else "#8a5a00",
                              warn_bg="#3d3420" if dark else "#fff6e0",
                              accent_bg="#1f3550" if dark else "#e8f0fb")
        rc = self.runColors
        card = QFrame(self.splitter)
        card.setObjectName("trackcvgRunCard")
        card.setMinimumWidth(240)
        card.setStyleSheet(
            "QFrame#trackcvgRunCard { background-color: %(card)s; "
            "border: 1px solid %(border)s; border-radius: 8px; }"
            "QFrame#trackcvgRunCard QLabel { background: transparent; border: none; }"
            "QLabel#runMuted { color: %(muted)s; }"
            "QFrame#runRule { background-color: %(border)s; border: none; }"
            "QProgressBar { background-color: %(border)s; border: none; "
            "border-radius: 3px; }"
            "QProgressBar::chunk { background-color: %(accent)s; border-radius: 3px; }"
            "QPushButton#runLogButton { background-color: %(card)s; color: %(accent)s; "
            "border: 1px solid %(border)s; border-radius: 6px; padding: 6px 10px; "
            "}"
            "QPushButton#runLogButton:hover { background-color: %(accent_bg)s; "
            "color: %(accent)s; border-color: %(accent)s; }"
            "QPushButton#runLogButton:pressed { background-color: %(border)s; }"
            % rc)
        layout = QVBoxLayout(card)
        layout.setContentsMargins(16, 14, 16, 14)
        layout.setSpacing(6)

        def muted(text=""):
            w = QLabel(text, card)
            w.setObjectName("runMuted")
            return w

        def rule():
            w = QFrame(card)
            w.setObjectName("runRule")
            w.setFixedHeight(1)
            layout.addSpacing(8)
            layout.addWidget(w)
            layout.addSpacing(8)

        # title and state
        head = QHBoxLayout()
        title = QLabel(self.tr("Run"), card)
        f = title.font()
        f.setBold(True)
        f.setPointSizeF(f.pointSizeF() * 1.3)
        title.setFont(f)
        head.addWidget(title)
        head.addStretch(1)
        head.addWidget(self.labelStatus)     # moved from the toolbar
        layout.addLayout(head)
        layout.addSpacing(6)

        # progress
        row = QHBoxLayout()
        self.runStep = QLabel(card)
        self.runPercent = QLabel(card)
        row.addWidget(self.runStep)
        row.addStretch(1)
        row.addWidget(self.runPercent)
        layout.addLayout(row)
        self.runProgress = QProgressBar(card)
        self.runProgress.setRange(0, 1000)
        self.runProgress.setTextVisible(False)
        self.runProgress.setFixedHeight(6)
        layout.addWidget(self.runProgress)
        self.runTime = muted()
        self.runUpdated = muted()
        # answer of the solver to Write results now / Stop run
        self.runAction = QLabel(card)
        self.runAction.setStyleSheet("color: %s;" % rc["accent"])
        self.runAction.setWordWrap(True)
        self.runAction.hide()
        # files that could not be read (left out until they can)
        self.runReadErrors = QLabel(card)
        self.runReadErrors.setWordWrap(True)
        self.runReadErrors.setStyleSheet("QLabel { color: %(warn_fg)s; background-color: %(warn_bg)s; "
                                         "border-radius: 4px; padding: 4px 6px; }" % rc)
        self.runReadErrors.hide()
        layout.addWidget(self.runTime)
        layout.addWidget(self.runUpdated)
        layout.addWidget(self.runAction)
        layout.addWidget(self.runReadErrors)
        rule()

        # run information
        grid = QGridLayout()
        grid.setHorizontalSpacing(12)
        grid.setVerticalSpacing(8)
        # time and steps are in the progress lines above
        self.runFields = {}
        for i, (key, label) in enumerate((("dt", self.tr("Time step")),
                                          ("mesh", self.tr("Mesh")),
                                          ("version", self.tr("Version")),
                                          ("files", self.tr("Monitoring")))):
            grid.addWidget(muted(label), i, 0)
            value = QLabel(card)
            value.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            value.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            value.setWordWrap(True)
            grid.addWidget(value, i, 1)
            self.runFields[key] = value
        grid.setColumnStretch(1, 1)
        layout.addLayout(grid)
        rule()

        # minimum and maximum of the variables solved, at the last listing step
        self.runFieldBox = QWidget(card)
        box = QVBoxLayout(self.runFieldBox)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(6)
        row = QHBoxLayout()
        row.addWidget(muted(self.tr("Field values")))
        row.addStretch(1)
        self.runFieldStep = muted()
        row.addWidget(self.runFieldStep)
        box.addLayout(row)
        self.runFieldGrid = QGridLayout()
        self.runFieldGrid.setHorizontalSpacing(10)
        self.runFieldGrid.setVerticalSpacing(3)
        self.runFieldGrid.setColumnStretch(0, 1)
        for col, text in ((1, self.tr("min")), (2, self.tr("max"))):
            w = muted(text)
            w.setAlignment(Qt.AlignmentFlag.AlignRight)
            self.runFieldGrid.addWidget(w, 0, col)
        self.runFieldRows = []               # [name, min, max] labels
        box.addLayout(self.runFieldGrid)
        layout.addWidget(self.runFieldBox)
        self.runFieldRule = QFrame(card)
        self.runFieldRule.setObjectName("runRule")
        self.runFieldRule.setFixedHeight(1)
        layout.addSpacing(8)
        layout.addWidget(self.runFieldRule)
        layout.addSpacing(8)

        # solver warnings
        layout.addWidget(muted(self.tr("Solver warnings")))
        self.runWarnings = QLabel(card)
        self.runWarnings.setWordWrap(True)
        self.runWarnings.setTextFormat(Qt.TextFormat.RichText)
        layout.addWidget(self.runWarnings)
        links = QVBoxLayout()
        links.setSpacing(6)
        self.runLogButtons = {}
        for name in ("run_solver.log", "warnings.log"):
            b = QPushButton(self.tr("Open %s") % name, card)
            b.setObjectName("runLogButton")
            b.setToolTip(self.tr("Open %s in the file viewer") % name)
            b.setCursor(Qt.CursorShape.PointingHandCursor)
            b.clicked.connect(lambda checked=False, n=name: self.openRunFile(n))
            links.addWidget(b)
            self.runLogButtons[name] = b
        layout.addSpacing(4)
        layout.addLayout(links)
        layout.addStretch(1)

        # the card scrolls when the window is not high enough
        scroll = QScrollArea(self.splitter)
        scroll.setWidget(card)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        scroll.setMinimumWidth(card.minimumWidth())
        scroll.setStyleSheet("QScrollArea, QScrollArea > QWidget > QWidget "
                             "{ background: transparent; }")
        self.runCardWidget = card
        sizes = self.splitter.sizes()
        self.splitter.addWidget(scroll)
        self.splitter.setStretchFactor(2, 0)
        self.splitter.setSizes([sizes[0], max(sizes[1] - 300, 400), 300])
        self.showRunCard()


    def openRunFile(self, name):
        """Open a log file of the run in the file viewer of the GUI."""
        d = getattr(self, "dataDir", None) or self.caseName
        if d:
            from code_saturne.gui.base.QFileEditor import QFileEditor
            viewer = QFileEditor(parent=self, case_dir=d, readOnly=True,
                                 noOpen=True, useHighlight=False)
            path = os.path.join(d, name)
            viewer.openFile(path)
            viewer.show()

            # select the file in the explorer once its directory is loaded
            # (QFileSystemModel reads it in the background)
            tree = viewer.explorer.explorer
            model = tree.model()

            def select(loaded=None):
                index = model.index(path)
                if not index.isValid():
                    return
                tree.setCurrentIndex(index)
                tree.scrollTo(index)
                try:
                    model.directoryLoaded.disconnect(select)
                except (TypeError, RuntimeError):
                    pass

            model.directoryLoaded.connect(select)
            select()


    @staticmethod
    def _ago(seconds):
        if seconds < 60:
            return "%d s ago" % max(0, seconds)
        if seconds < 3600:
            return "%d min ago" % (seconds // 60)
        if seconds < 86400:
            return "%d h ago" % (seconds // 3600)
        return "%d days ago" % (seconds // 86400)


    def readErrors(self):
        """
        [(file name, reason)] of the files that could not be read at the
        last update.
        """
        errors = []
        if getattr(self, "run", None) is not None:
            errors += [(os.path.basename(tp.path), tp.error)
                       for tp in self.run.files.values() if getattr(tp, "error", None)]
        if getattr(self, "runInfo", None) is not None:
            errors += sorted(self.runInfo.errors.items())
        return errors


    def runActionText(self, ri, word):
        """
        Where the requests of Write results now and Stop run stand: sent,
        read by the solver (echoed in its log), done.
        """
        stop = getattr(self, "stopRequest", None)
        if stop is not None and ri is not None:
            if ri._ctrl != stop[0] and ri._ctrl is not None and ri._ctrl[0] == "nt":
                if ri.ended:
                    return self.tr("Stopped on request at %s %s") % (word.lower(),
                                                                      format(ri.nt_max, ","))
                return self.tr("Stopping at %s %s...") % (word.lower(), format(ri.nt_max, ","))
            return self.tr("Stop requested, waiting for the solver...")
        res = getattr(self, "resultsRequest", None)
        if res is not None and ri is not None:
            if ri.post_step is not None and ri.post_step != res[0]:
                n = format(ri.post_step, ",")
                if ri.nt_cur is not None and ri.nt_cur > ri.post_step:
                    return self.tr("Results written at %s %s") % (word.lower(), n)
                return self.tr("Results to be written at %s %s...") % (word.lower(), n)
            return self.tr("Results requested, waiting for the solver...")
        return ""


    def showRunCard(self):
        """Fill the run card from the run information."""
        if not hasattr(self, "runFields"):
            return
        ri = getattr(self, "runInfo", None)
        dash = "–"
        fmt_n = lambda n: format(n, ",")
        fmt_t = lambda t: "%.4g s" % t

        # steady or local time step: no physical time, progress in iterations
        steady = ri is not None and ri.dt_type in (STEADY, LOCAL)
        word = self.tr("Iteration") if steady else self.tr("Step")
        if ri is None or ri.nt_cur is None:
            self.runStep.setText(word + " " + dash)
        elif ri.nt_max is not None:
            self.runStep.setText("%s %s / %s" % (word, fmt_n(ri.nt_cur), fmt_n(ri.nt_max)))
        else:
            self.runStep.setText("%s %s" % (word, fmt_n(ri.nt_cur)))

        p = ri.progress if ri is not None else None
        self.runProgress.setValue(int(round(1000 * p)) if p is not None else 0)
        self.runPercent.setText("%d %%" % int(100 * p) if p is not None else "")

        parts = []
        if ri is not None and ri.t_cur is not None and not steady:
            if ri.t_max is not None:
                parts.append("t = %.4g / %s" % (ri.t_cur, fmt_t(ri.t_max)))
            else:
                parts.append("t = " + fmt_t(ri.t_cur))
        if ri is not None and ri.nt_max is not None and ri.nt_cur is not None:
            left = fmt_n(max(0, ri.nt_max - ri.nt_cur))
            parts.append(self.tr("%s iterations left") % left if steady
                         else self.tr("%s steps left") % left)
        self.runTime.setText("  ·  ".join(parts))
        mtime = ri.log_mtime if ri is not None else None
        self.runUpdated.setText(self.tr("Log updated %s") % self._ago(time.time() - mtime)
                                if mtime else "")
        self.runAction.setText(self.runActionText(ri, word))
        self.runAction.setVisible(bool(self.runAction.text()))
        errors = self.readErrors()
        if len(errors) == 1:
            text = self.tr("\u26a0 %s not readable") % errors[0][0]
        else:
            text = self.tr("\u26a0 %d files not readable") % len(errors)
        self.runReadErrors.setText(text if errors else "")
        self.runReadErrors.setToolTip(
            self.tr("Left out until they can be read:") + "\n"
            + "\n".join("%s: %s" % e for e in errors) if errors else "")
        self.runReadErrors.setVisible(bool(errors))

        f = self.runFields
        dt = dash
        if ri is not None and ri.dt_type is not None:
            if ri.dt_type == STEADY:
                dt = self.tr("steady")
            elif ri.dt_type == CONSTANT and ri.dt_ref is not None:
                dt = self.tr("%s, constant") % fmt_t(ri.dt_ref)
            elif ri.dt_type == ADAPTIVE:
                dt = self.tr("variable")
                if ri.dt_cur is not None:
                    dt = self.tr("%s, variable") % fmt_t(ri.dt_cur)
            else:
                dt = self.tr("local (pseudo-steady)")
        f["dt"].setText(dt)
        f["mesh"].setText(self.tr("%s cells") % fmt_n(ri.n_cells)
                          if ri is not None and ri.n_cells is not None else dash)
        f["version"].setText(ri.version if ri is not None and ri.version else dash)
        files = []
        if self.run is not None:
            if "residuals" in self.run.files:
                files.append(self.tr("residuals"))
            n = len([k for k in self.run.files if k.startswith("probes_")])
            if n:
                files.append(self.tr("%d probe files") % n)
        f["files"].setText(" + ".join(files) if files else dash)

        rc = self.runColors
        extrema = ri.field_extrema if ri is not None else []
        self.runFieldBox.setVisible(bool(extrema))
        self.runFieldRule.setVisible(bool(extrema))
        if extrema:
            self.runFieldStep.setText("%s %s" % (word.lower(), fmt_n(ri.field_step))
                                      if ri.field_step is not None else "")
            rows, grid = self.runFieldRows, self.runFieldGrid
            card = self.runCardWidget
            while len(rows) < len(extrema):
                labels = [QLabel(card) for i in range(3)]
                for col, w in enumerate(labels):
                    if col:
                        w.setAlignment(Qt.AlignmentFlag.AlignRight)
                    w.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
                    grid.addWidget(w, len(rows) + 1, col)
                rows.append(labels)
            for i, labels in enumerate(rows):
                shown = i < len(extrema)
                for w in labels:
                    w.setVisible(shown)
                if shown:
                    n, a, b = extrema[i]
                    labels[0].setText(n if len(n) <= 24 else n[:21] + "...")
                    labels[0].setToolTip(n)
                    labels[1].setText(_compact(a))
                    labels[2].setText(_compact(b))
        warns = ri.warnings if ri is not None else []
        if not warns:
            self.runWarnings.setText("<span style='color:%s'>%s</span>"
                                     % (rc["muted"], self.tr("No warnings")))
        else:
            esc = lambda t: t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            items = "".join("<div style='margin-top:4px'>%s%s</div>"
                            % (esc(t if len(t) <= 70 else t[:67] + "..."),
                               " <span style='color:%s'>×%d</span>" % (rc["muted"], k)
                               if k > 1 else "")
                            for t, k in warns[:6])
            more = ""
            if len(warns) > 6:
                more = "<div style='margin-top:4px; color:%s'>%s</div>" \
                    % (rc["muted"], self.tr("and %d more") % (len(warns) - 6))
            n = ri.n_warnings
            # titles inside the warning box, under its heading
            self.runWarnings.setText(
                "<table width='100%%' cellpadding='6' style='background-color:%s;'>"
                "<tr><td><span style='color:%s'><b>⚠ %s</b></span>%s%s</td></tr></table>"
                % (rc["warn_bg"], rc["warn_fg"],
                   self.tr("1 warning") if n == 1 else self.tr("%d warnings") % n,
                   items, more))
        d = getattr(self, "dataDir", None) or self.caseName
        for name, b in self.runLogButtons.items():
            b.setVisible(bool(d) and os.path.isfile(os.path.join(d, name)))


    def caseClose(self, *args):
        """
        public slot

        Close the current run, after asking whether to save the state of the
        curves (Cancel keeps the run open). Return True if it was closed.
        """
        if self.caseName != None:
            title = self.tr("Close Case")
            msg   = self.tr("Save current state?")
            reply = QMessageBox.question(self, title, msg,
                                         _msgbox_yes_no() | _msgbox_cancel(),
                                         _msgbox_cancel())
            if reply == _msgbox_yes():
                self.SaveState()
            elif reply != _msgbox_no():
                return False

        self.lineEditCase.setText("")
        self.caseName = None
        self.fileList = []
        self.run = None
        self.runInfo = None
        self.dataDir = None
        self.fileKeys = {}
        self.listFileProbes = {}
        self.setTreeModel()
        self.updateView()
        return True


    def closeEvent(self, event):
        """
        public slot

        try to quit all the current MainWindow
        """
        if self.caseName != None and not self.caseClose():
            event.ignore()               # Cancel: the window stays open
            return

        settings = QSettings()

        # size and position only: the toolbars are laid out by toolbarBand
        settings.setValue("MainWindow/Geometry",
                          self.saveGeometry())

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
        # time plot files, run state and control_file are in the execution
        # directory of the solver
        self.dataDir = _exec_dir(self.caseName)
        self.stopRequest = self.resultsRequest = None
        self.run = RunTimePlots(self.dataDir)
        self.runInfo = RunInfo(self.dataDir)
        self.fileKeys = {}
        self.run.update()
        self.runInfo.update()
        self.addFieldExtrema()
        self.addNewFiles()
        self.LoadState()
        self.setTreeModel()


    def addFieldExtrema(self):
        """
        Minimum and maximum of the variables solved, read in run_solver.log,
        listed with the time plot files once the first values are logged.
        """
        if self.run is not None and self.runInfo is not None \
           and self.runInfo.field_plot.names:
            self.run.files.setdefault("field_extrema", self.runInfo.field_plot)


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
            entry = [fname, tp.path, status, plot_id, len(tp.names) + 1]
            if key == "field_extrema":
                # under the residuals, before the probe files
                pos = len([e for e in self.fileList
                           if self.fileKeys.get(e[0]) == "residuals"])
                self.fileList.insert(pos, entry)
            else:
                self.fileList.append(entry)
            self.listFileProbes[fname] = [item_class(i, name, status, plot_id,
                                                     strip_ext=False)
                                          for i, name in enumerate(tp.names)]
            for itm in self.listFileProbes[fname]:
                itm.source = tp          # probe coordinates for the tooltips
            self.fileKeys[fname] = key
            added = True
        return added


    def setTreeModel(self):
        tv = self.treeViewDirectory
        # rows unfolded by the user, kept when the tree is built again (new
        # files); the first time, the probes are folded
        old = getattr(self, "modelCases", None)
        expanded = None
        if old is not None and tv.model() is old:
            expanded = set()
            def walk(parent):
                for r in range(old.rowCount(parent)):
                    i = old.index(r, 0, parent)
                    if old.rowCount(i) > 0:
                        if tv.isExpanded(i):
                            expanded.add(i.internalPointer().header)
                        walk(i)
            walk(QModelIndex())
        self.modelCases = CaseStandardItemModel(self.parent, self.fileList, self.listFileProbes)
        tv.setModel(self.modelCases)
        model = self.modelCases

        def setup(parent):
            for row in range(model.rowCount(parent)):
                i = model.index(row, 0, parent)
                t = i.internalPointer()
                if not t.isFile():
                    continue
                # file rows span both columns, their count is drawn on the right
                tv.setFirstColumnSpanned(row, parent, True)
                if expanded is not None:
                    unfold = t.header in expanded
                else:
                    unfold = not (t.isGroup() or t.item.name.startswith("probes_"))
                tv.setExpanded(i, unfold)
                setup(i)
        setup(QModelIndex())
        header = tv.header()
        header.setStretchLastSection(False)
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        header.setSectionResizeMode(1, QHeaderView.ResizeMode.Fixed)
        header.resizeSection(1, 56)
        self.modelCases.dataChanged.connect(self.treeViewChanged)


    def slotCurveClicked(self, index):
        """
        Click on the dot of a curve (or file) to show or hide it, on the plot
        number of a shown curve to choose the plot of the selected curves.
        A click elsewhere only selects (Ctrl and Shift for several rows).
        """
        if not index.isValid():
            return
        item = index.internalPointer()
        if item.isGroup():
            # no action on all the probes at once: the click unfolds the row
            tv = self.treeViewDirectory
            first = index.sibling(index.row(), 0)
            tv.setExpanded(first, not tv.isExpanded(first))
            return
        if index.column() == 1:
            if item.isFile() or item.item.status != "on":
                return
            n = self.askPlot(index)
            if n:
                self.setCurves(self.targetRows(index), plot=n)
            return
        tv = self.treeViewDirectory
        pos = self.pressTracker.pos
        if pos is not None and pos.x() - tv.visualRect(index).left() <= _DOT_AREA:
            self.toggleCurves([index])


    def slotCurveMenu(self, pos):
        """
        Context menu of the curve list: show the selected curves (or all the
        curves of the selected files) in a plot, or hide them.
        """
        tv = self.treeViewDirectory
        index = tv.indexAt(pos)
        if not index.isValid() or index.internalPointer().isGroup():
            return
        sel = tv.selectionModel()
        if not sel.isRowSelected(index.row(), index.parent()):
            sel.select(index, QItemSelectionModel.SelectionFlag.ClearAndSelect
                       | QItemSelectionModel.SelectionFlag.Rows)
        targets = self.targetRows(index)
        n = len(self.curveItems(targets))
        menu = QMenu(tv)
        title = menu.addAction(self.tr("%d curve(s)") % n)
        title.setEnabled(False)
        menu.addSeparator()
        closed = self.closedPlots([c for idx in targets
                                   if not idx.internalPointer().isGroup()
                                   for c in idx.internalPointer().leaves()])
        for k in range(1, len(self.dc.plots) + 1):
            if k in closed:
                act = menu.addAction(self.tr("Show in plot %d (%s)") % (k, closed[k]))
                act.setEnabled(False)
            else:
                act = menu.addAction(self.tr("Show in plot %d") % k)
            act.setData(k)
        menu.addSeparator()
        hide = menu.addAction(self.tr("Hide"))
        gpos = tv.viewport().mapToGlobal(pos)
        act = menu.exec(gpos) if hasattr(menu, "exec") else menu.exec_(gpos)
        if act is None:
            return
        if act is hide:
            self.setCurves(targets, show=False)
        elif act.data():
            self.setCurves(targets, show=True, plot=int(act.data()))


    def askPlot(self, index):
        """
        Menu of the plots under the cell of index; return the chosen plot
        number or None.
        """
        tv = self.treeViewDirectory
        menu = QMenu(tv)
        closed = self.closedPlots([c for idx in self.targetRows(index)
                                   if not idx.internalPointer().isGroup()
                                   for c in idx.internalPointer().leaves()])
        for k in range(1, len(self.dc.plots) + 1):
            if k in closed:
                act = menu.addAction(self.tr("Plot %d (%s)") % (k, closed[k]))
                act.setEnabled(False)
            else:
                act = menu.addAction(self.tr("Plot %d") % k)
            act.setData(k)
        gpos = tv.viewport().mapToGlobal(tv.visualRect(index).bottomLeft())
        act = menu.exec(gpos) if hasattr(menu, "exec") else menu.exec_(gpos)
        return int(act.data()) if act is not None else None


    def targetRows(self, index):
        """
        Rows an action applies to: the selected rows if the row of index is
        part of the selection, the row of index otherwise.
        """
        sel = self.treeViewDirectory.selectionModel()
        if sel is not None and sel.isRowSelected(index.row(), index.parent()):
            rows = sel.selectedRows(0)
            if rows:
                return rows
        return [index.sibling(index.row(), 0)]


    def curveItems(self, indexes):
        """
        Curve items of rows (all the curves of a file row), without
        duplicates.
        """
        items = []
        for idx in indexes:
            if idx.internalPointer().isGroup():
                continue
            for c in idx.internalPointer().leaves():
                if c.item not in items:
                    items.append(c.item)
        return items


    def toggleCurves(self, indexes):
        """
        Show the curves of rows if some are hidden, hide them otherwise.
        """
        items = self.curveItems(indexes)
        show = not all(itm.status == "on" for itm in items)
        self.setCurves(indexes, show=show)


    def curveFamily(self, file_name):
        """
        Curves that may share a plot: the residuals, the field extrema, or
        the probes of one quantity (the components of a vector or tensor
        count as one quantity).
        """
        return _curve_family(self.fileKeys.get(file_name, file_name))


    def plotFamilies(self, moved=()):
        """
        {plot number: set of the curve families shown in it}, without the
        curve items in moved (about to be moved or hidden).
        """
        n_plots = len(self.dc.plots)
        out = {}
        for entry in self.fileList:
            fam = self.curveFamily(entry[0])
            for itm in self.listFileProbes[entry[0]]:
                if itm.status == "on" and itm not in moved:
                    k = min(max(int(itm.subplot_id), 1), n_plots)
                    out.setdefault(k, set()).add(fam)
        return out


    def closedPlots(self, curves):
        """
        {plot number: reason} of the plots the curve items (TreeItems) cannot
        go to: plots holding the other family of curves.
        """
        fams = set(self.curveFamily(c.parentItem.header) for c in curves)
        n_plots = len(self.dc.plots)
        if len(fams) > 1:
            reason = self.tr("different kinds of curves")
            return dict((k, reason) for k in range(1, n_plots + 1))
        moved = set(c.item for c in curves)
        closed = {}
        for k, present in self.plotFamilies(moved).items():
            other = sorted(present - fams)
            if other:
                closed[k] = _family_title(other[0])
        return closed


    def autoPlots(self, files, curves):
        """
        Plots of the files whose curves are about to be shown: the plot of
        their curves already shown, or, for a quantity not shown yet whose
        plot holds other curves, the first empty plot (if any); never a plot
        holding the other family of curves (residuals or not).
        Return ({file item: plot number} for the files to move, [file items
        that cannot be shown]).
        """
        n_plots = len(self.dc.plots)
        clamp = lambda k: min(max(int(k), 1), n_plots)
        occupied = {}                  # plot -> names of the files shown in it
        for entry in self.fileList:
            for itm in self.listFileProbes[entry[0]]:
                if itm.status == "on":
                    occupied.setdefault(clamp(itm.subplot_id), set()).add(entry[0])
        families = lambda k: set(self.curveFamily(n) for n in occupied.get(k, ()))
        targets, refused = {}, []
        for f in files:
            name = f.header
            fam = self.curveFamily(name)
            shown = [c for c in f.childItems if c.item.status == "on"]
            if shown:
                targets[f] = clamp(shown[0].item.subplot_id)
                continue
            new = [c for c in curves if c.parentItem is f]
            if not new:
                continue
            current = clamp(new[0].item.subplot_id)
            others = occupied.get(current, set()) - set([name])
            if others:
                empty = [k for k in range(1, n_plots + 1) if not occupied.get(k)]
                if empty:
                    targets[f] = empty[0]
                    occupied[empty[0]] = set([name])
                    continue
                if families(current) - set([fam]):
                    # no empty plot: a plot of the same family, if any
                    same = [k for k in range(1, n_plots + 1)
                            if occupied.get(k) and families(k) == set([fam])]
                    if not same:
                        refused.append(f)
                        continue
                    current = same[0]
                    targets[f] = current
            occupied.setdefault(current, set()).add(name)
        return targets, refused


    def setCurves(self, indexes, show=None, plot=None):
        """
        Show or hide the curves of rows (all the curves of a file row) and/or
        move them to a plot, then update the file rows and the plots.
        """
        model = self.modelCases
        files, curves = [], []
        for idx in indexes:
            if idx.internalPointer().isGroup():
                continue
            for c in idx.internalPointer().leaves():
                if c not in curves:
                    curves.append(c)
                if c.parentItem not in files:
                    files.append(c.parentItem)

        # residuals never share a plot with the other curves
        if show is not False and plot is not None:
            closed = self.closedPlots(curves)
            if plot in closed:
                self.statusbar.showMessage(
                    self.tr("Plot %d holds %s: a plot shows the residuals, the field "
                            "extrema or the probes of one quantity") % (plot, closed[plot]),
                    8000)
                return

        # curves shown without a chosen plot: placed automatically
        targets = {}
        if show and plot is None:
            targets, refused = self.autoPlots(files, curves)
            if refused:
                curves = [c for c in curves if c.parentItem not in refused]
                files = [f for f in files if f not in refused]
                self.statusbar.showMessage(
                    self.tr("No plot available: a plot shows the residuals, the field "
                            "extrema or the probes of one quantity (add a plot or "
                            "hide some curves)"), 8000)

        for c in curves:
            if show is not None:
                c.item.status = "on" if show else "off"
            if plot is not None:
                c.item.subplot_id = plot
            elif c.parentItem in targets:
                c.item.subplot_id = targets[c.parentItem]

        for f in files:
            on = [c.item.status == "on" for c in f.childItems]
            f.item.status = "on" if all(on) else ("onoff" if any(on) else "off")
            ids = set(c.item.subplot_id for c in f.childItems)
            f.item.subplot_id = ids.pop() if len(ids) == 1 else -1
            row = [e[0] for e in self.fileList].index(f.header)
            entry = self.fileList[row]
            self.fileList[row] = [entry[0], entry[1], f.item.status,
                                  f.item.subplot_id, entry[4]]
        for f in files:
            model.emitChanged(model.createIndex(f.row(), 0, f))
        self.syncCurves()


    def treeViewChanged(self, topLeft, bottomRight):
        """
        Curves selected or moved to another plot: no file is read again.
        """
        self.syncCurves()


    def openCase(self, dirName):

        self.caseName = str(dirName)
        if getattr(self, "dc", None) is not None:
            self.dc.exportDir = self.caseName
        self.lineEditCase.setText(self.caseName)
        self.lineEditCase.setToolTip(self.caseName)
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

        # directory chosen first: nothing changes if the choice is cancelled
        title = self.tr("Choose a result directory")

        if self.caseName:
            path = os.path.dirname(os.path.abspath(self.caseName))   # RESU
        else:
            path = os.getcwd()
            dataPath = os.path.join(path, "..", "RESU")
            if os.path.isdir(dataPath): path = dataPath

        dirName = getexistingdirectory(self, title, path)
        if not dirName:
            return

        # then the current run is closed (Cancel keeps it)
        if self.caseName != None and not self.caseClose():
            return

        self.openCase(dirName)


    @staticmethod
    def _refreshLabel(t):
        if t <= 0:
            return "Off"
        if t >= 60 and t % 60 == 0:
            return "%d min" % (t // 60)
        return "%g s" % t


    def setRefreshChoice(self, t):
        """
        Select refresh time t (seconds) in the list, adding it if needed.
        """
        combo = self.comboBoxRefresh
        i = combo.findData(t)
        if i < 0:
            values = [combo.itemData(k) for k in range(combo.count())]
            pos = len([v for v in values if v < t])
            combo.insertItem(pos, self._refreshLabel(t), t)
            i = pos
        combo.setCurrentIndex(i)
        self.timeRefresh = float(t)
        self.startRefreshTimer()


    def slotShowValues(self, checked):
        """
        Show or not the values of the curves under the mouse (kept in the
        preferences).
        """
        self.dc.setHoverEnabled(checked)
        QSettings().setValue("MainWindow/ShowValues", bool(checked))


    def slotRefreshChoice(self, i):
        """
        Private slot.
        """
        t = self.comboBoxRefresh.itemData(i)
        if t is not None:
            self.timeRefresh = float(t)
            self.startRefreshTimer()


    def slotTimer(self):
        """
        Automatic refresh. The solver keeps the residuals and probe values in
        its write buffers (residuals flushed once an hour): while the run is
        running, ask it to flush them, as Refresh now does, so that the next
        reading gets them.
        """
        if getattr(self, "runRunning", False):
            control = os.path.join(getattr(self, "dataDir", None) or self.caseName,
                                   "control_file")
            # not again while the previous commands are not read
            if not os.path.exists(control):
                self.writeControl("flush")
        self.updateView()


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
        self.subplotNumber = self.comboBoxPlots.currentIndex() + 1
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
        if self.runInfo is not None:
            self.runInfo.update()
        if self.run is not None:
            self.run.update()
            self.addFieldExtrema()
            if self.addNewFiles():
                self.setTreeModel()
            else:
                # numbers of curves shown in the file rows
                self.treeViewDirectory.viewport().update()
        self.syncCurves()
        self.showRunStatus()
        self.showRunCard()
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

        # field extrema: minimum and/or maximum as chosen in their plot
        curves = {}
        for (key, column), plot_id in wanted.items():
            if key == "field_extrema":
                mode = self.dc.extremaMode(self.dc.plotIndex(plot_id))
                for part in ("min", "max"):
                    if mode in (part, "both"):
                        curves[(key, (column, part))] = plot_id
            else:
                curves[(key, column)] = plot_id
        for k in self.dc.shownCurves():
            if k not in curves:
                self.dc.hideCurve(*k)

        # log scale for the plots showing residuals only
        content = [set() for p in self.dc.plots]
        for (key, column), plot_id in wanted.items():
            content[self.dc.plotIndex(plot_id)].add(key == "residuals")
        for i, kinds in enumerate(content):
            self.dc.setPlotLog(i, kinds == {True})

        files_in_plot = [set() for p in self.dc.plots]
        for (key, column), plot_id in wanted.items():
            files_in_plot[self.dc.plotIndex(plot_id)].add(key)

        for i in range(len(self.dc.plots)):
            self.dc.setExtremaSelectorVisible(i, "field_extrema" in files_in_plot[i])

        for (key, column), plot_id in curves.items():
            tp = self.run.files[key]
            part = None
            if key == "field_extrema":
                column, part = column
            if column >= tp.values.shape[1]:
                continue        # run_solver.log written again, no values yet
            x, x_label = self.curveAbscissa(tp)
            if part is not None:
                # same color for the minimum and the maximum, dashed minimum
                # when both are shown
                y = tp.minima[:, column] if part == "min" else tp.maxima[:, column]
                both = self.dc.extremaMode(self.dc.plotIndex(plot_id)) == "both"
                self.dc.showCurve(key, (column, part), plot_id,
                                  "%s %s" % (tp.names[column], part),
                                  _curve_color(column), x, y, x_label,
                                  dashed=both and part == "min")
                continue
            if key == "residuals":
                name = _display_name(tp.names[column])
            else:
                name = tp.names[column]
                probe_files = [k for k in files_in_plot[self.dc.plotIndex(plot_id)]
                               if k.startswith("probes_")]
                if len(probe_files) > 1:
                    name = key[len("probes_"):] + " · " + name
            # a probe keeps the same color in all its plots
            self.dc.showCurve(key, column, plot_id, name, _curve_color(column),
                              x, tp.values[:, column], x_label)

        # plot titles and vertical axis labels
        for i, keys in enumerate(files_in_plot):
            if not keys:
                title, y_label = "", None
            elif keys == set(["residuals"]):
                title, y_label = "Residuals", "Residual"
            elif len(keys) == 1:
                key = list(keys)[0]
                title = _file_title(key)
                y_label = key[len("probes_"):] if key.startswith("probes_") else None
            elif len(set(_curve_family(k) for k in keys)) == 1 \
                    and list(keys)[0].startswith("probes_"):
                # components of one quantity
                fam = _curve_family(list(keys)[0])
                title, y_label = _family_title(fam), fam[len("probes_"):]
            elif "residuals" in keys:
                title, y_label = "Residuals and probes", None
            else:
                title, y_label = "Probes", None
            self.dc.setPlotTitle(i, title, y_label)

        self.dc.applyScales()


    def curveAbscissa(self, tp):
        """
        Abscissa of the curves of a time plot file. The "t" column of the
        probe files is not a physical time in steady and local time step
        runs: the time grows by the reference time step at each iteration
        (forced to 1 for steady runs, so "t" is already the iteration), so
        iterations are shown, as for the residuals.
        """
        ri = self.runInfo
        if tp.x_kind != "time" or ri is None:
            return tp.x, tp.x_label
        if ri.dt_type == STEADY:
            return tp.x, "Iteration"
        if ri.dt_type == LOCAL:
            # t = t_prev + (n - nt_prev) dt_ref (setup.log)
            if ri.dt_ref and ri.nt_prev is not None and ri.t_prev is not None:
                return ri.nt_prev + numpy.rint((tp.x - ri.t_prev) / ri.dt_ref), "Iteration"
            return tp.x, "Pseudo-time"
        return tp.x, tp.x_label


    def showRunStatus(self):
        """
        State of the run, in the run card: from the run_status.* files
        written by the run script (same order as cs_case.get_case_state), or
        finished if there are none left and the solver logged the end of the
        calculation.
        """
        if self.run is None or self.caseName is None:
            self.labelStatus.setVisible(False)
            self.runRunning = False
            for b in (getattr(self, "pushButtonWriteResults", None),
                      getattr(self, "pushButtonStop", None)):
                if b is not None:
                    b.setEnabled(False)
            return
        state = None
        dirs = [self.dataDir, self.caseName] if self.dataDir != self.caseName \
            else [self.caseName]
        for name, label, fg, bg in _RUN_STATES:
            if any(os.path.isfile(os.path.join(d, "run_status." + name)) for d in dirs):
                state = (label, fg, bg)
                break
        if state is None and self.runInfo is not None and self.runInfo.ended:
            state = _RUN_ENDED
        if state is None:
            label, fg, bg = "", self.dc.colors["muted"], self.dc.colors["border"]
        else:
            label, fg, bg = state
        running = label == "Running" and not (self.runInfo is not None and self.runInfo.ended)
        self.runRunning = running
        for b in (getattr(self, "pushButtonWriteResults", None),
                  getattr(self, "pushButtonStop", None)):
            if b is not None:
                b.setEnabled(running)
        text = "\u25CF  " + label if label else ""
        self.labelStatus.setText(text)
        self.labelStatus.setStyleSheet("QLabel { color: %s; background-color: %s; "
                                       "border-radius: 11px; padding: 3px 12px; "
                                       "}" % (fg, bg))
        self.labelStatus.setVisible(bool(text))


    def showReadStatus(self):
        """
        Time of the last update and files read, or the lines skipped because
        they did not match the header.
        """
        if self.run is None:
            return
        # files that could not be read: left out until they can
        errors = ["%s (%s)" % e for e in self.readErrors()]
        if errors:
            self.statusbar.showMessage(self.tr("Not readable, left out: ") + ", ".join(errors))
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
            return
        n_probes = len([k for k in self.run.files if k.startswith("probes_")])
        files = []
        if "residuals" in self.run.files:
            files.append(os.path.basename(self.run.files["residuals"].path))
        if n_probes:
            files.append(self.tr("%d probe files") % n_probes)
        self.statusbar.showMessage(self.tr("Updated at %s  ·  %s read")
                                   % (QTime.currentTime().toString("HH:mm:ss"),
                                      " and ".join(files)))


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
            self.setRefreshChoice(self.timeRefresh)
            self.comboBoxPlots.setCurrentIndex(int(self.subplotNumber) - 1)


    def writeControl(self, command):
        """
        Command for the running solver, in the control_file of its execution
        directory, read (then removed) by the solver at each time step;
        appended, so that commands not read yet are kept.
        """
        name = os.path.join(getattr(self, "dataDir", None) or self.caseName, "control_file")
        with open(name, "a") as f:
            f.write(command + "\n")
        # the solver reads it at its next time step: refresh a bit later
        # (timer owned by the window, so it dies with it)
        if getattr(self, "flushTimer", None) is None:
            self.flushTimer = QTimer(self)
            self.flushTimer.setSingleShot(True)
            self.flushTimer.timeout.connect(self.updateView)
        self.flushTimer.start(3000)


    def slotWriteResults(self):
        """
        Outputs of all the writers at the current time step (writer 0).
        """
        if not self.caseName:
            return
        self.writeControl("postprocess_time_step 0")
        # answer: a new "postprocess_time_step" line in the log
        ri = self.runInfo
        self.resultsRequest = (ri.post_step if ri is not None else None,)
        self.showRunCard()


    def slotStopRun(self):
        """
        Stop at the current time step: the last time step becomes the current
        one, so the run ends normally (checkpoint, final outputs).
        """
        if not self.caseName:
            return
        answer = QMessageBox.question(
            self, self.tr("Stop run"),
            self.tr("Stop the run at the current time step?\n\n"
                    "A checkpoint and the final outputs are written; the run "
                    "can be continued from this checkpoint."),
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Cancel)
        if answer != QMessageBox.StandardButton.Yes:
            return
        self.writeControl("max_time_step 0")
        # answer: a new "max_time_step" line in the log
        ri = self.runInfo
        self.stopRequest = (ri._ctrl if ri is not None else None,)
        self.showRunCard()


    def slotRefresh(self):
        """
        Ask the running solver to write its buffered logs and time plot
        values now, through the control_file read at each time step.
        """
        if not self.caseName:
            return

        self.writeControl("flush")
        self.statusbar.showMessage(self.tr("Refresh requested to the solver"), 5000)


#-------------------------------------------------------------------------------
# Main Window for code_saturne
#-------------------------------------------------------------------------------

class MainViewSaturne(QMainWindow, Ui_MainForm, MainView):

    # QMainWindow comes first in the bases: without this, its closeEvent
    # would be used and the state never offered for saving
    closeEvent = MainView.closeEvent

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
        self.runInfo = None
        self.dataDir = None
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

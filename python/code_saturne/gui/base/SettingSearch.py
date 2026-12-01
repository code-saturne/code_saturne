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
This module defines the search of a setting among the pages of the GUI.

The texts of the widgets of each page (labels, check boxes, group boxes,
tabs, combo box items), with their status tips and the code_saturne key
words of their tool tips, are read from the source of the page and form
modules, without importing them. A search returns the matching widgets
with their page; the page may then be opened and the widget shown.

This module defines the following classes and functions:
- SettingIndex
- SettingSearchWidget
- revealSetting
- flashWidget
"""

#-------------------------------------------------------------------------------
# Standard modules
#-------------------------------------------------------------------------------

import html
import importlib.util
import re
import sys

#-------------------------------------------------------------------------------
# Third-party modules
#-------------------------------------------------------------------------------

from code_saturne.gui.base.QtCore    import *
from code_saturne.gui.base.QtGui     import *
from code_saturne.gui.base.QtWidgets import *

#-------------------------------------------------------------------------------
# Application modules
#-------------------------------------------------------------------------------

from code_saturne.gui.base.Toolbox import tr as page_tr

#-------------------------------------------------------------------------------
# Index of the settings
#-------------------------------------------------------------------------------

# Pages built for each zone: their settings are reached through the first
# zone of the folder.
_ZONE_FOLDERS = {
    "Boundary conditions": ("BoundaryConditionsView",
                            "BoundaryConditionsViewNeptune"),
    "Volume conditions": ("VolumicConditionsView",),
}

# Modules imported by a page which are dialogs or editors, not part of it.
_EXCLUDED = re.compile(r"Dialog|QMeg|Editor|Viewer|MainForm|BrowserForm")

_PAGE_RE = re.compile(
    r'page_name == tr\("([^"]+)"\)\s*:(.*?)(?=\n\s*elif page_name ==|\n\s*else:\s*\n\s*raise|\Z)',
    re.S)
_IMPORT_PAGE_RE = re.compile(r'import code_saturne\.gui\.(case|base)\.(\w+) as Page')
_IMPORT_RE = re.compile(r'^\s*(?:from|import) code_saturne\.gui\.(case|base)\.(\w+)', re.M)
_FROM_IMPORT_RE = re.compile(
    r'^\s*from code_saturne\.gui\.(case|base)\.(\w+)\s+import\s+\(?([\w\s,]+)\)?', re.M)
_FORM_RE = re.compile(r'^\s*from code_saturne\.gui\.(case|base)\.(\w+)\s+import\s+\(?\s*Ui_', re.M)

# Items of combo boxes added in the pages through a ComboModel
_COMBO_MODEL_RE = re.compile(r'self\.(\w+)\s*=\s*ComboModel\(\s*self\.(\w+)')
_ADD_ITEM_RE = re.compile(
    r'self\.(\w+)\.addItem\(\s*self\.tr\(\s*"((?:[^"\\]|\\.)*)"\s*\)\s*(?:,\s*["\']([^"\']*)["\'])?')
_ADD_ITEM_DICT_RE = re.compile(r'self\.(\w+)\.addItem\(\s*self\.tr\(\s*(\w+)\[\w+\]\s*\)')
_DICT_ITEM_RE = re.compile(r'"([^"]+)"\s*:\s*"((?:[^"\\]|\\.)*)"')

# Greek letters of the labels, also searched for by their names
_GREEK = {'\u03b1': 'alpha', '\u03b2': 'beta', '\u03b3': 'gamma',
          '\u03b4': 'delta', '\u03b5': 'epsilon', '\u03b8': 'theta',
          '\u03ba': 'kappa', '\u03bb': 'lambda', '\u03bc': 'mu',
          '\u03bd': 'nu', '\u03c1': 'rho', '\u03c3': 'sigma',
          '\u03c4': 'tau', '\u03c6': 'phi', '\u03c9': 'omega'}

# Calls of the generated forms giving a text to a widget, for every
# binding: _translate("Form", "text") or
# QCoreApplication.translate("Form", u"text", None)
_TEXT_RE = re.compile(
    r'self\.(\w+)\.(setText|setTitle|setItemText|setTabText|setStatusTip'
    r'|setToolTip|setPlaceholderText)\((.*?)(?:_translate|QCoreApplication\.translate)'
    r'\(\s*"[^"]*"\s*,\s*u?"((?:[^"\\]|\\.)*)"')
_TAB_RE = re.compile(r'indexOf\(self\.(\w+)\)')
_KEYWORD_RE = re.compile(r'key\s*words?\s*:\s*([A-Za-z0-9_, ]+)', re.I)


def _source(module):
    """
    Return the source of a module without importing it, or None.
    """
    try:
        spec = importlib.util.find_spec(module)
        if spec is None or not spec.origin or not spec.origin.endswith('.py'):
            return None
        with open(spec.origin, encoding='utf-8') as f:
            return f.read()
    except Exception:
        return None


def _plain(text):
    """
    Plain text of a (possibly rich) text of a form.
    """
    if '\\' in text:
        text = re.sub(r'\\u([0-9a-fA-F]{4})', lambda m: chr(int(m.group(1), 16)), text)
        text = re.sub(r'\\(.)', lambda m: ' ' if m.group(1) in 'nt' else m.group(1), text)
    text = re.sub(r'<[^>]+>', ' ', text)
    text = re.sub(r'</?\w*$', '', text)
    text = html.unescape(text).replace('&', '')
    return ' '.join(text.split())


class SettingEntry:
    """
    A widget of a page which may be searched for.
    """

    def __init__(self, page, form, name, text):
        self.page = page          # page name, as in the tree
        self.form = form          # module of the form defining the widget
        self.name = name          # object name of the widget
        self.text = text          # text shown for the widget
        self.zone = False         # page built for each zone of a folder
        self.module = None        # 'neptune_cfd' or 'code_saturne' when the
                                  # page has a variant for each solver
        self.extra = []           # status tip, tool tip, key words

    def haystack(self):
        h = ' '.join([self.text, self.page] + self.extra).lower()
        for c, name in _GREEK.items():
            if c in h:
                h += ' ' + h.replace(c, name)
        return h


class SettingIndex:
    """
    Index of the texts of the widgets of the pages.
    """

    def __init__(self):
        self.entries = []
        self.__build()


    def __modules_of_page(self, package, module):
        """
        Page module and the modules of the sub-widgets it builds (one
        level).
        """
        modules = [(package, module)]
        src = _source('code_saturne.gui.%s.%s' % (package, module)) or ''
        body = re.sub(r'^\s*(from|import) .*$', '', src, flags=re.M)
        for pkg, name, names in _FROM_IMPORT_RE.findall(src):
            if not name.endswith('View') or _EXCLUDED.search(name) \
               or (pkg, name) in modules:
                continue
            classes = [n.strip() for n in names.split(',')
                       if n.strip().endswith('View')]
            if any(re.search(r'\b%s\s*\(' % c, body) for c in classes):
                modules.append((pkg, name))
        return modules


    def __forms_of(self, src):
        forms = []
        for fpkg, fname in _FORM_RE.findall(src):
            if not _EXCLUDED.search(fname):
                full = 'code_saturne.gui.%s.%s' % (fpkg, fname)
                if full not in forms:
                    forms.append(full)
        return forms


    def __read_combo_items(self, page, form, src, zone):
        """
        Items added to combo boxes through a ComboModel in a page.
        """
        combos = dict(_COMBO_MODEL_RE.findall(src))
        items = [(m, t, k) for m, t, k in _ADD_ITEM_RE.findall(src)]
        for m, d in _ADD_ITEM_DICT_RE.findall(src):
            for block in re.findall(r'\b%s\s*=\s*\{([^}]*)\}' % d, src):
                items += [(m, t, k) for k, t in _DICT_ITEM_RE.findall(block)]
        for model, text, key in items:
            if model not in combos:
                continue
            text = _plain(text)
            if len(text) < 2:
                continue
            e = SettingEntry(page, form, combos[model], text)
            e.zone = zone
            if key:
                e.extra = [key]
            self.entries.append(e)


    def __read_form(self, page, form, zone):
        src = _source(form)
        if not src:
            return
        texts, extras = {}, {}
        for name, call, args, text in _TEXT_RE.findall(src):
            text = _plain(text)
            if not text:
                continue
            if call == 'setTabText':
                m = _TAB_RE.search(args)
                if m:
                    name = m.group(1)
                texts.setdefault(name, []).append(text)
            elif call in ('setStatusTip', 'setToolTip'):
                extra = extras.setdefault(name, [])
                if call == 'setStatusTip':
                    extra.append(text)
                else:
                    for k in _KEYWORD_RE.findall(text):
                        extra.append(k.strip())
                    extra.append(text)
            else:
                texts.setdefault(name, []).append(text)

        for name, values in texts.items():
            if name.endswith('Action'):
                continue
            for text in values:
                if len(text) < 2 or not re.search(r'[A-Za-z]{2}', text) \
                   or text in ('Form', 'TextLabel', 'PushButton', 'CheckBox',
                               'GroupBox', 'RadioButton', 'Tab 1', 'Tab 2'):
                    continue
                e = SettingEntry(page, form, name, text)
                e.zone = zone
                e.extra = extras.get(name, [])
                self.entries.append(e)


    def __build(self):
        src = _source('code_saturne.gui.base.Toolbox') or ''
        # Pages with a variant for each solver are chosen with
        # "if case.xmlRootNode().tagName == "NEPTUNE_CFD_GUI": ... else: ..."
        pages = []
        for page, block in _PAGE_RE.findall(src):
            if 'NEPTUNE_CFD_GUI' in block and re.search(r'\n\s*else\s*:', block):
                first, second = re.split(r'\n\s*else\s*:', block, maxsplit=1)
                for solver, part in (('neptune_cfd', first), ('code_saturne', second)):
                    for package, module in _IMPORT_PAGE_RE.findall(part):
                        pages.append((page, package, module, False, solver))
            else:
                for package, module in _IMPORT_PAGE_RE.findall(block):
                    pages.append((page, package, module, False, None))
        for page, modules in _ZONE_FOLDERS.items():
            for module in modules:
                solver = None
                if len(modules) > 1:
                    solver = 'neptune_cfd' if 'Neptune' in module else 'code_saturne'
                pages.append((page, 'case', module, True, solver))

        seen = set()
        for page, package, module, zone, solver in pages:
            page = page_tr(page)
            for pkg, name in self.__modules_of_page(package, module):
                if (page, name) in seen:
                    continue
                seen.add((page, name))
                src = _source('code_saturne.gui.%s.%s' % (pkg, name)) or ''
                forms = self.__forms_of(src)
                n = len(self.entries)
                for form in forms:
                    self.__read_form(page, form, zone)
                if forms:
                    self.__read_combo_items(page, forms[0], src, zone)
                for e in self.entries[n:]:
                    e.module = solver

        # Same text for the same page only once
        unique, keys = [], set()
        for e in self.entries:
            k = (e.page, e.text.lower(), e.module)
            if k not in keys:
                keys.add(k)
                unique.append(e)
        self.entries = unique


    def search(self, query, module=None, limit=60):
        """
        Entries matching all the words of query, best matches first; only
        those of the given solver module for pages with a variant for each.
        """
        words = query.lower().split()
        if not words:
            return []
        q = ' '.join(words)
        found = []
        for i, e in enumerate(self.entries):
            if module and e.module and e.module != module:
                continue
            hay = e.haystack()
            if not all(w in hay for w in words):
                continue
            text = e.text.lower()
            if text.startswith(q):
                rank = 0
            elif all(w in text for w in words):
                rank = 1
            elif all(w in text + ' ' + e.page.lower() for w in words):
                rank = 2
            elif any(q == x.lower() for x in e.extra):
                rank = 2
            else:
                rank = 3
            found.append((rank, len(e.text), i, e))
        found.sort(key=lambda x: x[:3])
        return [x[3] for x in found[:limit]]

#-------------------------------------------------------------------------------
# Search field and results
#-------------------------------------------------------------------------------

class SettingSearchWidget(QWidget):
    """
    Search field, with the list of the matching settings below it.
    A setting is opened by a click or the Enter key; Escape ends the
    search.
    """

    if QT_API in ("PYQT5", "PYQT6"):
        settingActivated = pyqtSignal(object)
        searching = pyqtSignal(bool)
    else:
        settingActivated = Signal(object)
        searching = Signal(bool)

    def __init__(self, parent=None):
        QWidget.__init__(self, parent)
        self._index = None
        self.isPageShown = lambda entry: True
        self.module = None

        self.lineEdit = QLineEdit(self)
        self.lineEdit.setObjectName("lineEditSettingSearch")
        self.lineEdit.setPlaceholderText(self.tr("Search a setting (Ctrl+F)"))
        self.lineEdit.setClearButtonEnabled(True)
        self.lineEdit.setToolTip(
            self.tr("Search a setting by its label or its code_saturne "
                    "key word, then press Enter to open its page."))

        self.listResults = QListWidget(self)
        self.listResults.setObjectName("listWidgetSettingSearch")
        self.listResults.setUniformItemSizes(True)
        self.listResults.hide()

        self.labelNone = QLabel(self.tr("No setting found."), self)
        self.labelNone.setEnabled(False)
        self.labelNone.hide()

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.lineEdit)
        layout.addWidget(self.labelNone)
        layout.addWidget(self.listResults, 1)

        # Only the search field when no search is done, so that the tree
        # below keeps the space
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)

        self.lineEdit.textChanged.connect(self.__update)
        self.lineEdit.returnPressed.connect(self.__activateCurrent)
        self.lineEdit.installEventFilter(self)
        self.listResults.itemActivated.connect(self.__activate)
        self.listResults.itemClicked.connect(self.__activate)


    def index(self):
        if self._index is None:
            self._index = SettingIndex()
        return self._index


    def startSearch(self):
        self.lineEdit.setFocus(Qt.FocusReason.ShortcutFocusReason)
        self.lineEdit.selectAll()


    def endSearch(self):
        self.lineEdit.clear()


    def eventFilter(self, obj, event):
        if obj is self.lineEdit and event.type() == QEvent.Type.KeyPress:
            key = event.key()
            n = self.listResults.count()
            if key in (Qt.Key.Key_Down, Qt.Key.Key_Up) and n:
                row = self.listResults.currentRow()
                row = row + 1 if key == Qt.Key.Key_Down else row - 1
                self.listResults.setCurrentRow(max(0, min(n - 1, row)))
                return True
            if key == Qt.Key.Key_Escape:
                self.endSearch()
                return True
        return False


    def __update(self, text):
        self.listResults.clear()
        active = bool(text.strip())
        if active:
            for e in self.index().search(text, self.module):
                shown = self.isPageShown(e)
                if shown:
                    label = "%s  (%s)" % (e.text, e.page)
                else:
                    label = "%s  (%s, %s)" % (e.text, e.page,
                                              self.tr("page not used"))
                item = QListWidgetItem(label)
                item.setToolTip(self.tr("Page: %s") % e.page)
                item.setData(Qt.ItemDataRole.UserRole, e)
                if not shown:
                    font = item.font()
                    font.setItalic(True)
                    item.setFont(font)
                self.listResults.addItem(item)
            if self.listResults.count():
                self.listResults.setCurrentRow(0)
        found = self.listResults.count() > 0
        self.listResults.setVisible(active and found)
        self.labelNone.setVisible(active and not found)
        self.setSizePolicy(QSizePolicy.Policy.Preferred,
                           QSizePolicy.Policy.Expanding if active
                           else QSizePolicy.Policy.Maximum)
        self.searching.emit(active)


    def __activateCurrent(self):
        item = self.listResults.currentItem()
        if item is not None:
            self.__activate(item)


    def __activate(self, item):
        entry = item.data(Qt.ItemDataRole.UserRole)
        self.endSearch()
        self.settingActivated.emit(entry)

#-------------------------------------------------------------------------------
# Showing a setting in its page
#-------------------------------------------------------------------------------

class _Flash(QWidget):
    """
    Frame drawn for a while around a widget, to show where it is.
    """

    def __init__(self, parent, rect, duration):
        QWidget.__init__(self, parent)
        self.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        self.setGeometry(rect.adjusted(-4, -3, 4, 3))
        self.show()
        self.raise_()
        QTimer.singleShot(duration, self.deleteLater)

    def paintEvent(self, event):
        painter = QPainter(self)
        pen = QPen(self.palette().color(QPalette.ColorRole.Highlight))
        pen.setWidth(3)
        painter.setPen(pen)
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.drawRoundedRect(self.rect().adjusted(1, 1, -2, -2), 4, 4)
        painter.end()


def flashWidget(widget, other=None, duration=2000):
    """
    Draw a frame for a while around widget (and other, when they have the
    same parent widget), in the highlight color of the palette.
    """
    parent = widget.parentWidget()
    if parent is None:
        return None
    rect = widget.geometry()
    if other is not None and other.parentWidget() is parent:
        rect = rect.united(other.geometry())
    return _Flash(parent, rect, duration)


def _field_of(widget):
    """
    Input widget next to a label, in the layout of its parent.
    """
    if isinstance(widget, QLabel) and widget.buddy() is not None:
        return widget.buddy()
    parent = widget.parentWidget()
    if parent is None or parent.layout() is None:
        return None
    layouts = [parent.layout()]
    while layouts:
        lay = layouts.pop()
        if isinstance(lay, QGridLayout):
            i = lay.indexOf(widget)
            if i >= 0:
                row, col, rs, cs = lay.getItemPosition(i)
                for c in range(col + cs, lay.columnCount()):
                    item = lay.itemAtPosition(row, c)
                    if item is not None and item.widget() is not None:
                        return item.widget()
                return None
        elif isinstance(lay, QBoxLayout):
            i = lay.indexOf(widget)
            if i >= 0:
                for j in range(i + 1, lay.count()):
                    w = lay.itemAt(j).widget()
                    if w is not None:
                        return w
                return None
        for j in range(lay.count()):
            sub = lay.itemAt(j).layout()
            if sub is not None:
                layouts.append(sub)
    return None


def revealSetting(page, entry, scroll_area=None):
    """
    Show the widget of entry in page: select its tab, scroll to it, give
    the focus to its input field and draw a frame around them. Return
    False if the widget is not shown with the current choices of the page.
    """
    module = sys.modules.get(entry.form)
    classes = tuple(getattr(module, n) for n in dir(module)
                    if n.startswith('Ui_')) if module else ()

    def owned(w):
        while w is not None:
            if not classes or isinstance(w, classes):
                return True
            w = w.parentWidget()
        return False

    candidates = [w for w in page.findChildren(QWidget, entry.name) if owned(w)]
    for w in candidates:
        child, parent = w, w.parentWidget()
        while parent is not None and parent is not page:
            tabs = parent.parentWidget()
            if isinstance(parent, QStackedWidget) and isinstance(tabs, QTabWidget) \
               and tabs.indexOf(child) >= 0:
                tabs.setCurrentWidget(child)
            child, parent = parent, parent.parentWidget()

    shown = [w for w in candidates if w.isVisibleTo(page)]
    if not shown:
        return False

    widget = shown[0]
    field = _field_of(widget)
    target = field if field is not None and field.isVisibleTo(page) else widget
    if scroll_area is not None:
        scroll_area.ensureWidgetVisible(target)
    if target.focusPolicy() != Qt.FocusPolicy.NoFocus:
        target.setFocus(Qt.FocusReason.OtherFocusReason)
    flashWidget(widget, target if target is not widget else None)
    return True

#-------------------------------------------------------------------------------
# End of SettingSearch
#-------------------------------------------------------------------------------

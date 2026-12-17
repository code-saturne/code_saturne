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
This module defines a line edit widget for typed values, which may be
given either directly or through a reference to a notebook variable.

This module defines the following classes:
- ValueValidator
- ValueLineEdit
"""

#-------------------------------------------------------------------------------
# Library modules import
#-------------------------------------------------------------------------------

import re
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
from code_saturne.model.NotebookModel import VALUE_TYPES
from code_saturne.model.XMLengine import notebookName, notebookValue
from code_saturne.gui.base.FormulaButton import insert_beside

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("ValueLineEdit")
log.setLevel(GuiParam.DEBUG)

#-------------------------------------------------------------------------------
# Regular expressions used for parsing
#-------------------------------------------------------------------------------

_re_integer = re.compile(r'^[+-]?\d+$')
_re_integer_partial = re.compile(r'^[+-]?$')

_re_real = re.compile(r'^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$')
_re_real_partial = re.compile(r'^[+-]?\d*\.?\d*([eE][+-]?\d*)?$')

_re_name = re.compile(r'^[A-Za-z_][A-Za-z0-9_]*$')

# Notebook variable types which may be used for a given field type.
# An integer variable may be used where a real value is expected,
# the converse is not true.

_compatible_types = {'real':    ('real', 'integer'),
                     'integer': ('integer',),
                     'string':  ('string',)}

# Item data role holding the variable name in the completion model
# (the displayed text also shows the variable value).

_name_role = Qt.ItemDataRole.UserRole

#-------------------------------------------------------------------------------
# Validator
#-------------------------------------------------------------------------------

class ValueValidator(QValidator):
    """
    Validator for typed values (real, integer or string), with optional
    bounds, which also accepts the name of a notebook variable of a
    compatible type.

    The validator does not modify the widget it is attached to: the
    result of the last validation is stored in the 'state', 'value',
    'reference' and 'message' attributes, and the widget decides how
    to display it.
    """

    def __init__(self, parent=None, value_type='real',
                 min=None, max=None,
                 exclusive_min=False, exclusive_max=False):
        """
        Constructor.
        """
        QValidator.__init__(self, parent)

        self._type = 'real'
        self._min = None
        self._max = None
        self._exclusive_min = False
        self._exclusive_max = False
        self._notebook = None

        self.setValueType(value_type)
        self.setBounds(min, max, exclusive_min, exclusive_max)

        self.state = QValidator.State.Intermediate
        self.value = None
        self.reference = None
        self.message = ""


    def setValueType(self, value_type):
        """
        Set the expected value type ('real', 'integer' or 'string').
        """
        if value_type not in VALUE_TYPES:
            raise ValueError("Unknown value type: %s" % str(value_type))
        self._type = value_type


    def valueType(self):
        """
        Return the expected value type.
        """
        return self._type


    def setBounds(self, min=None, max=None,
                  exclusive_min=False, exclusive_max=False):
        """
        Set the bounds for numerical values. None means no bound.
        """
        for b in (exclusive_min, exclusive_max):
            if type(b) != bool:
                raise ValueError("The given parameter is not a boolean.")

        self._min = min
        self._max = max
        self._exclusive_min = exclusive_min
        self._exclusive_max = exclusive_max


    def setNotebook(self, notebook):
        """
        Set the notebook model used to resolve variable names.
        The given object must provide a getTypedVariables() method.
        None disables notebook references.
        """
        self._notebook = notebook


    def notebookNames(self):
        """
        Return the sorted list of notebook variables whose type is
        compatible with the expected value type.
        """
        names = []
        if self._notebook:
            accepted = _compatible_types[self._type]
            variables = self._notebook.getTypedVariables()
            for name, (vtype, value) in variables.items():
                if vtype in accepted:
                    names.append(name)
        return sorted(names)


    def acceptedVariables(self):
        """
        Return the sorted list of (name, value) of notebook variables
        which may be used as value: compatible type, and value within
        bounds. Values are given as strings.
        """
        accepted = []
        if self._notebook:
            variables = self._notebook.getTypedVariables()
            for name in self.notebookNames():
                if self.__checkReference(name)[0] \
                   == QValidator.State.Acceptable:
                    accepted.append((name, variables[name][1]))
        return accepted


    def rangeMessage(self):
        """
        Return a message describing the accepted range, or an empty
        string if the value is not bounded.
        """
        if self._type == 'string':
            return ""

        parts = []
        if self._min is not None:
            op = ">" if self._exclusive_min else ">="
            parts.append("%s %g" % (op, self._min))
        if self._max is not None:
            op = "<" if self._exclusive_max else "<="
            parts.append("%s %g" % (op, self._max))

        if not parts:
            return ""

        if self._type == 'integer':
            msg = self.tr("The integer value must be %s")
        else:
            msg = self.tr("The real value must be %s")

        return msg % " and ".join(parts)


    def __convert(self, text):
        """
        Convert a text to the expected type. Return None on failure.
        """
        try:
            if self._type == 'integer':
                return int(text)
            elif self._type == 'real':
                return float(text)
        except (TypeError, ValueError):
            return None
        return text


    def __checkBounds(self, value):
        """
        Return an empty string if the value is within bounds,
        or an explanatory message otherwise.
        """
        if self._type == 'string':
            return ""

        ok = True
        if self._min is not None:
            if self._exclusive_min:
                ok = value > self._min
            else:
                ok = value >= self._min
        if ok and self._max is not None:
            if self._exclusive_max:
                ok = value < self._max
            else:
                ok = value <= self._max

        if ok:
            return ""
        return self.rangeMessage()


    def __checkReference(self, name):
        """
        Check a notebook variable reference.
        Return a (state, value, reference, message) tuple.
        """
        Acceptable = QValidator.State.Acceptable
        Intermediate = QValidator.State.Intermediate

        variables = self._notebook.getTypedVariables()

        if name not in variables:
            msg = self.tr("Unknown notebook variable: %s") % name
            return (Intermediate, None, None, msg)

        vtype, text = variables[name]
        if vtype not in _compatible_types[self._type]:
            msg = self.tr("Notebook variable %s is of type %s, "
                          "a value of type %s is expected") \
                  % (name, vtype, self._type)
            return (Intermediate, None, None, msg)

        value = self.__convert(text)
        if value is None:
            msg = self.tr("The value of notebook variable %s "
                          "is not a valid %s") % (name, self._type)
            return (Intermediate, None, None, msg)

        msg = self.__checkBounds(value)
        if msg:
            return (Intermediate, value, name, msg)

        return (Acceptable, value, name, "")


    def check(self, text):
        """
        Analyze a text without storing the result.
        Return a (state, value, reference, message) tuple, where
        'value' is the typed value (resolved through the notebook if
        needed) and 'reference' the notebook variable name, or None.
        """
        Acceptable = QValidator.State.Acceptable
        Intermediate = QValidator.State.Intermediate
        Invalid = QValidator.State.Invalid

        text = str(text)

        # String values: any text is accepted, an exact match with a
        # string notebook variable is handled as a reference.

        if self._type == 'string':
            if self._notebook and _re_name.match(text):
                variables = self._notebook.getTypedVariables()
                if variables.get(text, (None,))[0] == 'string':
                    return self.__checkReference(text)
            return (Acceptable, text, None, "")

        # Numerical values

        if self._type == 'integer':
            re_full, re_partial = _re_integer, _re_integer_partial
        else:
            re_full, re_partial = _re_real, _re_real_partial

        if re_full.match(text):
            value = self.__convert(text)
            msg = self.__checkBounds(value)
            if msg:
                return (Intermediate, value, None, msg)
            return (Acceptable, value, None, "")

        if self._notebook and _re_name.match(text):
            if text in self._notebook.getTypedVariables():
                return self.__checkReference(text)

        if re_partial.match(text):
            return (Intermediate, None, None, self.rangeMessage())

        if self._notebook and _re_name.match(text):
            return self.__checkReference(text)

        return (Invalid, None, None, "")


    def validate(self, text, pos):
        """
        Validation method called by Qt.

        QValidator.State.Invalid       0  The string is clearly invalid.
        QValidator.State.Intermediate  1  The string is a plausible
                                          intermediate value during editing.
        QValidator.State.Acceptable    2  The string is acceptable as a
                                          final result.
        """
        result = self.check(text)
        self.state, self.value, self.reference, self.message = result

        return (self.state, text, pos)

#-------------------------------------------------------------------------------
# Line edit
#-------------------------------------------------------------------------------

def _formatValue(value):
    """
    Return the text of a value, real values being written as in the
    XML file.
    """
    if isinstance(value, float):
        return "%.12g" % value
    return str(value)


def _isDifferent(value, reference, default):
    """
    Return True if a value (or notebook reference) differs from a
    default value.
    """
    if reference:
        return True
    try:
        v = float(value)
        d = float(default)
    except (TypeError, ValueError):
        return str(value).strip() != str(default).strip()
    return abs(v - d) > 1.e-12 * max(1.0, abs(d))


_style_sheet = """
ValueLineEdit[valueState="invalid"]:enabled { color: #d0312d; }
ValueLineEdit[valueState="reference"] { color: #2f7fd0; }
"""

class ValueLineEdit(QLineEdit):
    """
    Line edit for a typed value, which may also be given as the name
    of a notebook variable. When a notebook variable is used, its
    value is displayed inside the field, after the variable name
    ("dt  = 0.05"). The tooltip defined in the form is kept, except for
    an invalid input, whose reason is given instead.

    When a default value is known, a value differing from it is shown
    on a colored background, with a button going back to the default
    value at the right of the field; the tooltip gives the default
    value, and the context menu also allows going back to it.

    Typical use in a view:

        self.lineEditDTREF.configure('real', min=0.0, exclusive_min=True)
        self.lineEditDTREF.setNotebookModel(NotebookModel(case))
        self.lineEditDTREF.bind(mdl.getTimeStep, mdl.setTimeStep,
                                default=0.1)
        self.lineEditDTREF.refresh()

    The model setter is called only with acceptable values, so the
    view does not need any validation code.

    A value given by a notebook variable is passed to the model setter
    as a value keeping the variable name (see NotebookReal and
    NotebookInteger in XMLengine), which the setter stores as any value:
    the variable name is then written in the XML element. The model
    getter returns such a value when the element holds a variable name.
    """

    if QT_API in ("PYQT5", "PYQT6"):
        valueChanged = pyqtSignal(object)
    else:
        valueChanged = Signal(object)

    def __init__(self, parent=None):
        """
        Constructor (a parent only, so the class may be used as a
        promoted widget in Qt Designer forms).
        """
        QLineEdit.__init__(self, parent)

        self._validator = ValueValidator(self)
        self.setValidator(self._validator)

        self._getter = None
        self._setter = None
        self._ref_error = ""
        self._ref_error_text = None
        self._unit_label = None
        self._loading = False
        self._default_tooltip = None
        self._default = None

        reset_icon = self.style().standardIcon(
            QStyle.StandardPixmap.SP_BrowserReload)
        self._reset_action = self.addAction(
            reset_icon, QLineEdit.ActionPosition.TrailingPosition)
        self._reset_action.setVisible(False)
        self._reset_action.triggered.connect(lambda checked=False:
                                             self.resetToDefault())

        self._label = QLabel(self)
        self._label.setStyleSheet("color: #808080;")
        transparent = Qt.WidgetAttribute.WA_TransparentForMouseEvents
        self._label.setAttribute(transparent)
        self._label.hide()

        self._completer_model = QStandardItemModel(self)
        completer = QCompleter(self._completer_model, self)
        completer.setCompletionRole(_name_role)
        completer.setCaseSensitivity(Qt.CaseSensitivity.CaseSensitive)
        self.setCompleter(completer)

        self.setProperty("valueState", "valid")
        self.setProperty("modified", False)
        self.setStyleSheet(_style_sheet)

        self.textChanged[str].connect(self.__slotTextChanged)


    def configure(self, value_type='real', min=None, max=None,
                  exclusive_min=False, exclusive_max=False):
        """
        Set the value type and bounds.
        """
        self._validator.setValueType(value_type)
        self._validator.setBounds(min, max, exclusive_min, exclusive_max)
        self.setStatusTip(self._validator.rangeMessage())
        self.__updateDisplay()


    def setUnit(self, unit):
        """
        Show the unit of the value in a label just after the field,
        following its visibility and enabled state. The field must
        already be in its layout (call it after setupUi).
        """
        if self._unit_label is not None:
            self._unit_label.setText(unit)
            return

        label = QLabel(unit, self.parentWidget())
        if not insert_beside(self, label, True):
            # Layout not handled: give the unit in the status tip.
            label.deleteLater()
            self.setStatusTip(self.tr("Unit: %s. %s")
                              % (unit, self._validator.rangeMessage()))
            return

        self._unit_label = label
        label.setVisible(not self.isHidden())
        label.setEnabled(self.isEnabled())


    def setVisible(self, visible):
        """
        Show or hide the field with its unit.
        """
        super(ValueLineEdit, self).setVisible(visible)
        if self._unit_label is not None:
            self._unit_label.setVisible(visible)


    def changeEvent(self, event):
        """
        Keep the unit enabled as the field.
        """
        super(ValueLineEdit, self).changeEvent(event)
        if event.type() == QEvent.Type.EnabledChange \
           and self._unit_label is not None:
            self._unit_label.setEnabled(self.isEnabled())


    def setValueType(self, value_type):
        """
        Change the value type, keeping the bounds.
        """
        self._validator.setValueType(value_type)
        self.setStatusTip(self._validator.rangeMessage())
        self.__updateDisplay()


    def setNotebookModel(self, notebook):
        """
        Allow references to the variables of the given notebook model.
        """
        self._validator.setNotebook(notebook)
        self.__updateDisplay()


    def bind(self, getter, setter, default=None):
        """
        Connect the field to model accessors.

        getter():         return the current value
        setter(value):    store a typed value
        default:          default value, or function returning it
                          (None if unknown)

        The value is not read here, so binding may be done before the
        model allows reading it; call refresh() to display it.
        """
        self._getter = getter
        self._setter = setter
        self._default = default


    def setDefault(self, default):
        """
        Set the default value, or a function returning it
        (None if unknown).
        """
        self._default = default
        self.__updateDisplay()


    def defaultValue(self):
        """
        Return the default value, or None if it is unknown.
        """
        default = self._default
        if callable(default):
            try:
                default = default()
            except Exception:
                return None
        return default


    def isModified(self):
        """
        Return True if the current value differs from the default value.
        """
        return bool(self.property("modified"))


    def resetToDefault(self):
        """
        Go back to the default value, storing it in the model.
        """
        default = self.defaultValue()
        if default is not None:
            self.setText(_formatValue(default))


    def refresh(self):
        """
        Display the value (or notebook reference) read from the model,
        without writing it back.
        """
        if self._getter is None:
            return

        value = self._getter()
        reference = notebookName(value)

        if reference:
            text = reference
        else:
            text = str(value)

        self._loading = True
        try:
            self.setText(text)
        finally:
            self._loading = False

        self.__updateDisplay()


    def apply(self):
        """
        Store the current value (or notebook reference) in the model,
        if it is acceptable.
        """
        self.__slotTextChanged(self.text())


    def value(self):
        """
        Return the typed value of the current text, or None if the
        text is not acceptable.
        """
        state, value, reference, message = self._validator.check(self.text())
        if state == QValidator.State.Acceptable:
            return value
        return None


    def reference(self):
        """
        Return the notebook variable referenced by the current text,
        or None.
        """
        state, value, reference, message = self._validator.check(self.text())
        if state == QValidator.State.Acceptable:
            return reference
        return None


    def isAcceptable(self):
        """
        Return True if the current text is acceptable.
        """
        state = self._validator.check(self.text())[0]
        return state == QValidator.State.Acceptable


    @Slot(str)
    def __slotTextChanged(self, text):
        """
        Update the display, and the model if the value is acceptable.
        """
        state, value, reference, message = self.__updateDisplay()

        if self._loading or state != QValidator.State.Acceptable:
            return

        if self._setter is not None:
            value = notebookValue(value, reference)
            self._setter(value)
            if notebookName(value):
                self.__checkReference(reference)

        self.valueChanged.emit(value)


    def __checkReference(self, reference):
        """
        Check that the model kept the notebook variable used for the
        value (a model method converting the value before storing it
        stores the value only).
        """
        value = self._getter()
        name = notebookName(value)
        if name is None and isinstance(value, str):
            # Getters returning the text of the element
            name = value.strip()
        if name != reference:
            self._ref_error = self.tr("This value can not be defined "
                                      "by a notebook variable")
            self._ref_error_text = self.text()
            self.__updateDisplay()


    def __updateDisplay(self):
        """
        Update colors, tooltip and the resolved value label.
        Return the result of the validation of the current text.
        """
        result = self._validator.check(self.text())
        state, value, reference, message = result

        if self._ref_error and reference and \
           self._ref_error_text == self.text():
            message = self._ref_error
            value_state = "invalid"
        elif state != QValidator.State.Acceptable:
            value_state = "invalid"
        elif reference:
            value_state = "reference"
        else:
            value_state = "valid"

        default = self.defaultValue()
        modified = False
        if default is not None and value_state != "invalid":
            modified = _isDifferent(value, reference, default)

        if self.property("valueState") != value_state \
           or self.property("modified") != modified:
            self.setProperty("valueState", value_state)
            self.setProperty("modified", modified)
            self.style().unpolish(self)
            self.style().polish(self)
            self.update()

        self._reset_action.setVisible(modified and not self.isReadOnly())
        if default is not None:
            self._reset_action.setToolTip(
                self.tr("Reset to default value (%s)") % _formatValue(default))

        # The tooltip of the form is kept, except for an invalid input,
        # whose reason is given instead. Forms set the tooltip after
        # construction, so it is saved on the first update.
        if self._default_tooltip is None:
            self._default_tooltip = self.toolTip()
        if value_state == "invalid":
            self.setToolTip(message or self._validator.rangeMessage())
        else:
            tooltip = self._default_tooltip or self._validator.rangeMessage()
            if default is not None:
                if tooltip:
                    tooltip += "\n"
                tooltip += self.tr("Default value: %s") % _formatValue(default)
            self.setToolTip(tooltip)

        if reference and value is not None:
            if isinstance(value, float):
                # Same format as for real values written to the XML file
                value = "%.12g" % value
            self._label.setText("= %s" % str(value))
            self._label.adjustSize()
            self._label.show()
            self.setTextMargins(0, 0, self._label.width() + 4, 0)
        else:
            self._label.hide()
            self.setTextMargins(0, 0, 0, 0)
        self.__placeLabel()

        return result


    def __placeLabel(self):
        """
        Place the resolved value label at the right of the field.
        """
        x = self.width() - self._label.width() - 6
        if self._reset_action.isVisible():
            # Leave room for the reset button
            x -= self.height()
        y = (self.height() - self._label.height()) // 2
        self._label.move(max(x, 0), max(y, 0))


    def paintEvent(self, event):
        """
        Tint a modified value.

        The tint is painted over the field rather than set in a style
        sheet, so that the application theme can not hide it.
        """
        QLineEdit.paintEvent(self, event)

        if self.property("modified"):
            painter = QPainter(self)
            painter.fillRect(self.rect().adjusted(2, 2, -2, -2),
                             QColor(255, 170, 0, 56))
            painter.end()


    def resizeEvent(self, event):
        """
        Keep the resolved value label in place.
        """
        QLineEdit.resizeEvent(self, event)
        self.__placeLabel()


    def __updateCompletion(self):
        """
        Update completion with the notebook variables which may be
        used, showing their values.
        """
        self._completer_model.clear()
        for name, value in self._validator.acceptedVariables():
            item = QStandardItem("%s   = %s" % (name, value))
            item.setData(name, _name_role)
            item.setEditable(False)
            self._completer_model.appendRow(item)


    def focusInEvent(self, event):
        """
        Update completion with the current notebook variables.
        """
        self.__updateCompletion()
        QLineEdit.focusInEvent(self, event)


    def contextMenuEvent(self, event):
        """
        Add going back to the default value to the standard menu.
        """
        menu = self.createStandardContextMenu()

        default = self.defaultValue()
        if default is not None:
            menu.addSeparator()
            action = menu.addAction(self.tr("Reset to default value (%s)")
                                    % _formatValue(default))
            action.setEnabled(self.isModified() and not self.isReadOnly())
            action.triggered.connect(lambda checked=False:
                                     self.resetToDefault())

        menu.exec(event.globalPos())
        menu.deleteLater()


    def mousePressEvent(self, event):
        """
        Propose the notebook variables which may be used when the
        field is clicked.
        """
        QLineEdit.mousePressEvent(self, event)

        if event.button() != Qt.MouseButton.LeftButton:
            return

        self.__updateCompletion()
        if self._completer_model.rowCount() > 0:
            completer = self.completer()
            completer.setCompletionPrefix("")
            completer.complete()

#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

# -*- coding: utf-8 -*-

# -------------------------------------------------------------------------------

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

# -------------------------------------------------------------------------------

"""
This module defines the HeadLosses model data management.

This module contains the following classes:
- HeadLosses
- HeadLossesView
"""

# -------------------------------------------------------------------------------
# Library modules import
# -------------------------------------------------------------------------------

import sys, logging
from functools import partial

# -------------------------------------------------------------------------------
# Third-party modules
# -------------------------------------------------------------------------------

from code_saturne.gui.base.QtCore import *
from code_saturne.gui.base.QtGui import *
from code_saturne.gui.base.QtWidgets import *

# -------------------------------------------------------------------------------
# Application modules import
# -------------------------------------------------------------------------------

from code_saturne.model.Common import GuiParam
from code_saturne.gui.base.QtPage import ComboModel
from code_saturne.gui.case.HeadLossesForm import Ui_HeadLossesForm
from code_saturne.model.LocalizationModel import LocalizationModel, Zone
from code_saturne.model.HeadLossesModel import HeadLossesModel
from code_saturne.model.NotebookModel import NotebookModel

# -------------------------------------------------------------------------------
# log config
# -------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("HeadLossesView")
log.setLevel(GuiParam.DEBUG)


# -------------------------------------------------------------------------------
# Main view class
# -------------------------------------------------------------------------------

class HeadLossesView(QWidget, Ui_HeadLossesForm):
    # TODO : unify redundant methods slotKxx, ... slotKzz, slotA11, ..., slotA33

    def __init__(self, parent=None):
        """
        Constructor
        """
        QWidget.__init__(self, parent)
        Ui_HeadLossesForm.__init__(self)
        self.setupUi(self)

        self.case = None
        self.zone = None
        self.model = None

    def setup(self, case, zone_name):
        self.case = case
        self.case.undoStopGlobal()
        localization_model = LocalizationModel("VolumicZone", self.case)
        for zone in localization_model.getZones():
            if zone.getLabel() == zone_name:
                self.zone = zone
        if self.zone.isNatureActivated("head_losses"):
            self.model = HeadLossesModel(self.case)
            self.initValueFields()
            self.selectHeadLossesZones()
            self.setConnections()
        else:  # TODO check if content of tab should remain visible
            self.displayDefaultView()
            self.setEnabled(False)
        self.case.undoStartGlobal()

    def initValueFields(self):
        """
        Set the type, bounds and model accessors of the value fields.
        """
        notebook = NotebookModel(self.case)
        for k in ('kxx', 'kyy', 'kzz'):
            field = getattr(self, 'lineEdit_' + k)
            field.configure('real', min=0.0)
            field.setNotebookModel(notebook)
            field.bind(partial(self.__getCoefficient, k),
                       partial(self.__setCoefficient, k))
        for a in ('a11', 'a12', 'a13', 'a21', 'a22', 'a23',
                  'a31', 'a32', 'a33'):
            field = getattr(self, 'lineEdit_' + a)
            field.configure('real')
            field.setNotebookModel(notebook)
            field.bind(partial(self.__getMatrixComponent, a),
                       partial(self.__setMatrixComponent, a))

    def __getCoefficient(self, k):
        """
        Return a head loss coefficient of the current zone.
        """
        return self.model.getCoefficient(self.zone.getCodeNumber(), k)

    def __setCoefficient(self, k, value):
        """
        Set a head loss coefficient of the current zone.
        """
        self.model.setCoefficient(self.zone.getCodeNumber(), k, value)

    def __getMatrixComponent(self, a):
        """
        Return a component of the change of reference frame matrix.
        """
        return self.model.getMatrixComponent(self.zone.getCodeNumber(), a)

    def __setMatrixComponent(self, a, value):
        """
        Set a component of the change of reference frame matrix.
        """
        self.model.setMatrixComponent(self.zone.getCodeNumber(), a, value)

    def setConnections(self):
        self.groupBox_3.clicked[bool].connect(self.slotTransfoMatrix)

    def selectHeadLossesZones(self):
        label = self.zone.getLabel()
        name = self.zone.getCodeNumber()

        if hasattr(self, "modelScalars"): del self.modelScalars
        log.debug("slotSelectHeadLossesZones label %s " % label)
        self.groupBoxDef.show()
        self.groupBox_3.show()
        self.lineEdit_kxx.refresh()
        self.lineEdit_kyy.refresh()
        self.lineEdit_kzz.refresh()

        if self.model.getMatrixChoice(name, 'choice') == 'on':
            self.groupBox_3.setChecked(True)
            checked = True
        else:
            self.groupBox_3.setChecked(False)
            checked = False

        self.slotTransfoMatrix(checked)

    def displayDefaultView(self):
        self.groupBoxDef.show()
        self.groupBox_3.setChecked(False)
        self.groupBox_3.hide()


    @Slot(bool)
    def slotTransfoMatrix(self, checked):
        self.groupBox_3.setFlat(not checked)
        zone_id = self.zone.getCodeNumber()

        if checked:
            self.model.setMatrixChoice(zone_id, 'choice', 'on')
            self.groupBox_3.setChecked(True)
            self.frameTransfo.show()
            for a in ('a11', 'a12', 'a13', 'a21', 'a22', 'a23',
                      'a31', 'a32', 'a33'):
                getattr(self, 'lineEdit_' + a).refresh()
        else:
            self.model.setMatrixChoice(zone_id, 'choice', 'off')
            self.frameTransfo.hide()
            a11, a12, a13, a21, a22, a23, a31, a32, a33 = 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0
            self.groupBox_3.setChecked(False)

            self.lineEdit_a11.setText(str(a11))
            self.lineEdit_a12.setText(str(a12))
            self.lineEdit_a13.setText(str(a13))
            self.lineEdit_a21.setText(str(a21))
            self.lineEdit_a22.setText(str(a22))
            self.lineEdit_a23.setText(str(a23))
            self.lineEdit_a31.setText(str(a31))
            self.lineEdit_a32.setText(str(a32))
            self.lineEdit_a33.setText(str(a33))


# -------------------------------------------------------------------------------
# Testing part
# -------------------------------------------------------------------------------


if __name__ == "__main__":
    pass

# -------------------------------------------------------------------------------
# End
# -------------------------------------------------------------------------------

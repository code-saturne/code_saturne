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
This GUI provides a simple way to display independant pages, in order to put
informations in the XML document, which reflets the treated case.

This module defines the following classes:
- NewCaseDialogView
- MainView

    @copyright: 1998-2026 EDF S.A., France
    @author: U{EDF<mailto:saturne-support@edf.fr>}
    @license: GNU GPL v2 or later, see COPYING for details.
"""

#-------------------------------------------------------------------------------
# Standard modules
#-------------------------------------------------------------------------------

import os, sys, signal, logging
import subprocess, platform

#-------------------------------------------------------------------------------
# Third-party modules
#-------------------------------------------------------------------------------

from code_saturne import get_cs_data_path

from code_saturne.gui.base.QtCore    import *
from code_saturne.gui.base.QtGui     import *
from code_saturne.gui.base.QtWidgets import *

#-------------------------------------------------------------------------------
# Application modules
#-------------------------------------------------------------------------------

from code_saturne.base import cs_info
from code_saturne.base.cs_exec_environment import \
    separate_args, update_command_single_value, assemble_args, enquote_arg
from code_saturne.base import cs_run_conf

try:
    from code_saturne.gui.base.MainForm import Ui_MainForm
    from code_saturne.gui.base.NewCaseDialogForm import Ui_NewCaseDialogForm
except:
    sys.path.insert(1, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "base"))
    from code_saturne.gui.base.MainForm import Ui_MainForm
    from code_saturne.gui.base.NewCaseDialogForm import Ui_NewCaseDialogForm

from code_saturne.gui.base import QtCase
from code_saturne.gui.base.QtPage import getexistingdirectory
from code_saturne.gui.base.QtPage import getopenfilename, getsavefilename

from code_saturne.gui.base.BrowserView import BrowserView
from code_saturne.gui.base.QtPage import showPageMessage
from code_saturne.gui.base.SettingSearch import revealSetting
from code_saturne.gui.base.Toolbox import displaySelectedPage
from code_saturne.gui.base.Toolbox import tr as page_tr
from code_saturne.model import XMLengine
from code_saturne.model.XMLinitialize import *
from code_saturne.model.XMLinitializeNeptune import *
from code_saturne.model.XMLmodel import *
from code_saturne.model.Common import GuiParam, XML_DOC_VERSION

try:
    import code_saturne.gui.case
except:
    sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from code_saturne.gui.case.WelcomeView import WelcomeView
from code_saturne.gui.case.XMLEditorView import XMLEditorView
from code_saturne.gui.case.BatchRunningDialogView import BatchRunningDialogView
from code_saturne.gui.case.OpenTurnsDialogView import OpenTurnsDialogView
from code_saturne.model.BatchRunningModel import BatchRunningModel
from code_saturne.model.IdentityAndPathesModel import IdentityAndPathesModel
from code_saturne.model.ScriptRunningModel import ScriptRunningModel
from code_saturne.model.SolutionDomainModel import getRunType
from code_saturne.base.cs_meg_to_c import meg_to_c_interpreter

if QT_API == "PYQT6":
    from code_saturne.gui.base import resource_base_rc

#-------------------------------------------------------------------------------
# Theme
#-------------------------------------------------------------------------------

def _apply_cs_theme(app, themes_dir, theme=None):
    """
    Apply QSS theme to the application.
    theme: 'dark', 'light', or None (reads from QSettings)
    Loads cs_theme_dark.qss or cs_theme_light.qss from the same directory.
    Falls back to cs_theme.qss if specific file not found.
    """

    if theme is None:
        settings = QSettings()
        if not settings.contains("MainWindow/Theme"):
            return
        theme = settings.value("MainWindow/Theme")

    qss_file = "cs_theme_%s.qss" % theme
    qss_path = os.path.join(themes_dir, qss_file)

    if not os.path.isfile(qss_path):
        qss_path = os.path.join(themes_dir, "cs_theme.qss")

    if os.path.isfile(qss_path):
        try:
            with open(qss_path, "r", encoding="utf-8") as f:
                app.setStyleSheet(f.read())
            settings = QSettings()
            settings.setValue("MainWindow/Theme", theme)
        except Exception as e:
            log.warning("Could not load %s: %s" % (qss_file, e))

#-------------------------------------------------------------------------------
# log config
#-------------------------------------------------------------------------------

logging.basicConfig()
log = logging.getLogger("MainView")
log.setLevel(GuiParam.DEBUG)

#-------------------------------------------------------------------------------
# New case dialog
#-------------------------------------------------------------------------------

class NewCaseDialogView(QDialog, Ui_NewCaseDialogForm):
    """
    Advanced dialog
    """
    def __init__(self, parent, pkg, path):
        """
        Constructor
        """
        QDialog.__init__(self, parent)

        Ui_NewCaseDialogForm.__init__(self)
        self.setupUi(self)

        self.package = pkg

        self.createMesh = False
        self.createPost = False
        self.copyFrom = False
        self.copyFromName = None
        self.caseName = None

        self.currentPath = path
        self.model = QFileSystemModel(self)
        self.model.setRootPath(self.currentPath)
        self.model.setFilter(QDir.Filter.Dirs)

        self.listViewDirectory.setModel(self.model)
        self.modelFolder = QStringListModel()
        self.listViewFolder.setModel(self.modelFolder)

        self.listViewDirectory.setRootIndex(self.model.index(self.currentPath))

        self.lineEditCurrentPath.setText(str(self.currentPath))

        self.pushButtonCopyFrom.setEnabled(False)

        self.listViewDirectory.doubleClicked[QModelIndex].connect(self.slotParentDirectory)
        self.listViewFolder.clicked[QModelIndex].connect(self.slotSelectFolder)
        self.lineEditCurrentPath.textChanged[str].connect(self.slotChangeDirectory)
        self.lineEditCaseName.textChanged[str].connect(self.slotChangeName)
        self.checkBoxPost.clicked.connect(self.slotPostStatus)
        self.checkBoxMesh.clicked.connect(self.slotMeshStatus)
        self.checkBoxCopyFrom.clicked.connect(self.slotCopyFromStatus)
        self.pushButtonCopyFrom.clicked.connect(self.slotCopyFromCase)


    @Slot("QModelIndex")
    def slotParentDirectory(self, index):
        if index.row() == 1 and index.column() == 0:
            # ".." change directory
            self.currentPath = os.path.abspath(os.path.join(self.currentPath, ".."))
            self.model.setRootPath(self.currentPath)
            self.listViewDirectory.setRootIndex(self.model.index(self.currentPath))
        elif index.row() > 1:
            self.currentPath = self.model.filePath(index)
            self.model.setRootPath(self.currentPath)
            self.listViewDirectory.setRootIndex(self.model.index(self.currentPath))
        self.lineEditCurrentPath.setText(str(self.currentPath))

        # construct list of study in current directory
        cpath = QDir(str(self.currentPath))
        cpath.setFilter(QDir.Filter.Dirs | QDir.Filter.NoSymLinks)
        lst = []
        self.modelFolder.setStringList([])
        for name in cpath.entryList():
            stud = True
            base = os.path.abspath(os.path.join(self.currentPath, str(name)))
            for rep in ['DATA',
                        'RESU',
                        'SRC']:
                directory = os.path.abspath(os.path.join(base, rep))
                if not(os.path.isdir(directory)):
                    stud = False
            if stud:
                lst.append(name)
        self.modelFolder.setStringList(lst)


    @Slot("QModelIndex")
    def slotSelectFolder(self, index):
        if index.row() > 1:
            self.lineEditCaseName.setText(str(self.model.fileName(index)))


    @Slot(str)
    def slotChangeDirectory(self, text):
        """
        change directory
        """
        if os.path.isdir(text):
            self.currentPath = str(text)
            self.model.setRootPath(self.currentPath)
            self.listViewDirectory.setRootIndex(self.model.index(self.currentPath))


    @Slot(str)
    def slotChangeName(self, text):
        """
        change case name
        """
        self.caseName = str(text)


    @Slot()
    def slotPostStatus(self):
        if self.checkBoxPost.isChecked():
            self.createPost = True
        else:
            self.createPost = False


    @Slot()
    def slotMeshStatus(self):
        if self.checkBoxMesh.isChecked():
            self.createMesh = True
        else:
            self.createMesh = False


    @Slot()
    def slotCopyFromStatus(self):
        if self.checkBoxCopyFrom.isChecked():
            self.copyFrom = True
            self.pushButtonCopyFrom.setEnabled(True)
            self.pushButtonCopyFrom.setStyleSheet("background-color: red")
        else:
            self.copyFrom = False
            self.pushButtonCopyFrom.setStyleSheet("background-color: green")
            self.pushButtonCopyFrom.setEnabled(False)


    @Slot()
    def slotCopyFromCase(self):
        title = self.tr("Choose an existing case")

        path = os.getcwd()
        dataPath = os.path.join(path, "..", "DATA")
        if os.path.isdir(dataPath): path = dataPath

        dirName = getexistingdirectory(self, title,
                                       path,
                                       QFileDialog.ShowDirsOnly |
                                       QFileDialog.DontResolveSymlinks)
        if not dirName:
            self.copyFromName = None
        else:
            self.copyFromName = str(dirName)
            self.pushButtonCopyFrom.setStyleSheet("background-color: green")


    @Slot()
    def accept(self):
        """
        Method called when user clicks 'OK'
        """
        if self.caseName is None or self.caseName == "":
            msg = "case name not defined"
            sys.stderr.write(msg + '\n')
        elif self.copyFrom == True and self.copyFromName is None:
            msg = "copy from case not defined"
            sys.stderr.write(msg + '\n')
        else:
            cmd = [os.path.join(self.package.get_dir("bindir"), self.package.name),
                   'create', '-c',
                   os.path.join(self.currentPath, self.caseName)]
            if self.copyFrom == True:
                cmd += ['--copy-from', self.copyFromName]

            p = subprocess.Popen(cmd,
                                 stdout=subprocess.PIPE,
                                 stderr=subprocess.PIPE,
                                 universal_newlines=True)
            output = p.communicate()
            if p.returncode != 0:
                sys.stderr.write(output[1] + '\n')

            if self.createMesh == True:
                path = os.path.join(self.currentPath, "MESH")
                if not os.path.isdir(path):
                    os.mkdir(path)
            if self.createPost == True:
                path = os.path.join(self.currentPath, "POST")
                if not os.path.isdir(path):
                    os.mkdir(path)

            self.currentPath = os.path.join(self.currentPath,
                                            self.caseName,
                                            "DATA")
            self.model.setRootPath(self.currentPath)
            self.listViewDirectory.setRootIndex(self.model.index(self.currentPath))
            self.lineEditCurrentPath.setText(str(self.currentPath))

            os.chdir(self.currentPath)
            QDialog.accept(self)


    def reject(self):
        """
        Method called when user clicks 'Cancel'
        """
        QDialog.reject(self)


#-------------------------------------------------------------------------------
# About dialog
#-------------------------------------------------------------------------------

class AboutDialog(QDialog):
    """
    Custom About dialog window displaying application information and logo.
    """
    def __init__(self, parent=None, title="", msg="", pixmap=None):
        super().__init__(parent)
        self.setWindowTitle(title)
        if pixmap and not pixmap.isNull():
            self.setWindowIcon(QIcon(pixmap))

        layout = QVBoxLayout(self)

        if pixmap and not pixmap.isNull():
            icon_label = QLabel(self)
            icon_label.setPixmap(pixmap)
            icon_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
            layout.addWidget(icon_label)
            layout.addSpacing(10)

        text_label = QLabel(msg, self)
        text_label.setTextFormat(Qt.TextFormat.RichText)
        text_label.setOpenExternalLinks(True)
        text_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextBrowserInteraction)
        layout.addWidget(text_label)

        buttons = getattr(QDialogButtonBox, 'StandardButton', QDialogButtonBox)
        button_box = QDialogButtonBox(buttons.Ok, self)
        button_box.accepted.connect(self.accept)
        layout.addWidget(button_box)


#-------------------------------------------------------------------------------
# Base Main Window
#-------------------------------------------------------------------------------

class MainView(object):
    """
    Abstract class
    """
    NextId = 1
    Instances = set()

    def __new__(cls, cmd_package = None, cmd_case = "", cmd_salome = None):
        """
        Factory
        """

        return MainViewSaturne.__new__(MainViewSaturne, cmd_package, cmd_case, cmd_salome)

    @staticmethod
    def updateInstances(qobj):
        """
        Overwrites the Instances set with a set that contains only those
        window instances that are still alive.
        """
        MainView.Instances = set([window for window \
                in MainView.Instances if isAlive(window)])


    def __highlightRunButton(self):
        """
        Make the button launching the computation, the main action of
        the interface, stand out in the toolbar: it is laid out as the
        other buttons, filled in green with a white bold text (contrast
        above 4.5:1 with light and dark themes), and keeps its text
        when the other buttons show their icon only.
        """
        style_sheet = (
            "QToolButton { background-color: #2e7d32; color: #ffffff;"
            " font-weight: bold; border: 1px solid #1b5e20;"
            " border-radius: 4px; padding: 2px 8px; }"
            "QToolButton:hover { background-color: #276c2c; }"
            "QToolButton:pressed { background-color: #1b5e20; }"
            "QToolButton:disabled { background-color: palette(mid);"
            " color: palette(button-text); border-color: palette(mid); }")

        self.runOrSubmitAction.setIconText(self.tr("Run calculation"))
        for toolbar in self.findChildren(QToolBar):
            button = toolbar.widgetForAction(self.runOrSubmitAction)
            if button is None:
                continue
            style = toolbar.toolButtonStyle()
            if style == Qt.ToolButtonStyle.ToolButtonIconOnly:
                style = Qt.ToolButtonStyle.ToolButtonTextBesideIcon
            button.setToolButtonStyle(style)
            button.setStyleSheet(style_sheet)


    def __initToolbarTexts(self):
        """
        Give each toolbar action a short text shown under its icon, and a
        tooltip telling what it does, with its shortcut. The texts may be
        hidden from the Window menu (the choice is kept).
        """
        actions = (
            (self.caseNewAction, self.tr("New case"),
             self.tr("Create a new study and case")),
            (self.fileOpenAction, self.tr("Open"),
             self.tr("Open an existing case")),
            (self.fileSaveAction, self.tr("Save"),
             self.tr("Save the current case")),
            (self.actionUndo, self.tr("Undo"),
             self.tr("Undo the last change")),
            (self.actionRedo, self.tr("Redo"),
             self.tr("Redo the last undone change")),
            (self.openXtermAction, self.tr("Terminal"),
             self.tr("Open a terminal in the case directory")),
            (self.displayCaseAction, self.tr("XML"),
             self.tr("Show the XML file of the case")),
            (self.openDataEditorAction, self.tr("Data files"),
             self.tr("Manage the files of the DATA directory")),
            (self.openSrcEditorAction, self.tr("User functions"),
             self.tr("Manage the user functions of the SRC directory")),
            (self.testUserCompilationAction, self.tr("Compile test"),
             self.tr("Test the compilation of the user functions of the "
                     "SRC directory")),
            (self.openResultsFileAction, self.tr("Results"),
             self.tr("Examine the output and log files of a run")),
            (self.editCouplingParametersAction, self.tr("Coupling"),
             self.tr("Edit the coupling parameters")),
            (self.runOrSubmitAction, self.tr("Run calculation"),
             self.tr("Run or submit the calculation")))

        for action, text, tip in actions:
            action.setIconText(text)
            shortcut = action.shortcut().toString(
                QKeySequence.SequenceFormat.NativeText)
            if shortcut:
                tip = "%s (%s)" % (tip, shortcut)
            action.setToolTip(tip)
            action.setStatusTip(tip)

        self.toolbarTextAction = QAction(self.tr("Toolbar texts"), self)
        self.toolbarTextAction.setCheckable(True)
        self.toolbarTextAction.setStatusTip(
            self.tr("Show the texts of the toolbar buttons under their icons"))
        self.menu_Window.insertAction(self.BrowserAction, self.toolbarTextAction)
        self.menu_Window.insertAction(self.BrowserAction, self.BrowserAction)

        shown = QSettings().value("MainWindow/ToolbarTexts", True)
        if isinstance(shown, str):
            shown = shown.lower() == 'true'
        self.toolbarTextAction.setChecked(bool(shown))
        self.__showToolbarTexts(bool(shown))
        self.toolbarTextAction.toggled.connect(self.__showToolbarTexts)


    def __showToolbarTexts(self, shown):
        """
        Show the texts of the toolbar buttons under their icons, or the
        icons only (the button running the computation keeps its text).
        """
        style = Qt.ToolButtonStyle.ToolButtonTextUnderIcon if shown \
            else Qt.ToolButtonStyle.ToolButtonIconOnly
        for toolbar in self.findChildren(QToolBar):
            toolbar.setToolButtonStyle(style)
        self.__highlightRunButton()
        QSettings().setValue("MainWindow/ToolbarTexts", bool(shown))


    def __initPageHeader(self):
        """
        Show the place of the displayed page in the tree above it, with a
        button opening the documentation of the page (also with F1).
        """
        self.pageHeader = QWidget(self.frame)
        self.pageHeader.setObjectName("pageHeader")
        layout = QHBoxLayout(self.pageHeader)
        layout.setContentsMargins(8, 4, 4, 4)

        self.labelPageTitle = QLabel(self.pageHeader)
        self.labelPageTitle.setObjectName("labelPageTitle")
        font = self.labelPageTitle.font()
        font.setBold(True)
        if font.pointSizeF() > 0:
            font.setPointSizeF(font.pointSizeF() * 1.2)
        self.labelPageTitle.setFont(font)

        self.toolButtonPageHelp = QToolButton(self.pageHeader)
        self.toolButtonPageHelp.setObjectName("toolButtonPageHelp")
        # The question mark of the style, as icon themes may give a
        # help icon looking like an error or a book.
        self.toolButtonPageHelp.setIcon(self.style().standardIcon(
            QStyle.StandardPixmap.SP_MessageBoxQuestion))
        self.toolButtonPageHelp.setText(self.tr("Help"))
        self.toolButtonPageHelp.setToolButtonStyle(
            Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.toolButtonPageHelp.setToolTip(
            self.tr("Open the documentation of this page (F1)"))
        self.toolButtonPageHelp.clicked.connect(self.slotPageHelp)

        layout.addWidget(self.labelPageTitle, 1)
        layout.addWidget(self.toolButtonPageHelp)

        grid = self.scrollArea.parentWidget().layout()
        grid.removeWidget(self.scrollArea)
        grid.addWidget(self.pageHeader, 0, 0, 1, 1)
        grid.addWidget(self.scrollArea, 1, 0, 1, 1)
        self.pageHeader.hide()

        self.shortcutHelp = QShortcut(
            QKeySequence(QKeySequence.StandardKey.HelpContents), self)
        self.shortcutHelp.activated.connect(self.slotPageHelp)
        self._pageHelpIndex = None


    def _updatePageHeader(self, index):
        """
        Show the place in the tree of the page of index.
        """
        model = self.Browser.model
        names = []
        i = index
        while i is not None and i.isValid():
            names.insert(0, str(model.data(i, Qt.ItemDataRole.DisplayRole)))
            i = model.parent(i)
        self.labelPageTitle.setText("  \u203a  ".join(names))
        self._pageHelpIndex = index
        self.pageHeader.show()


    def pageDocUrl(self, index):
        """
        Link to the documentation of the page of index in the tree: the
        link of the page, else of the folder holding it, else the index of
        the documentation.
        """
        model = self.Browser.model
        while index is not None and index.isValid():
            name = str(model.data(index, Qt.ItemDataRole.DisplayRole))
            if name in self._DOC_URLS:
                return self._DOC_URLS[name]
            index = model.parent(index)
        return self._BASE_URL + "/index.html"


    def slotPageHelp(self):
        """
        public slot

        open the documentation of the displayed page
        """
        if not hasattr(self, 'case'):
            return
        QDesktopServices.openUrl(QUrl(self.pageDocUrl(self._pageHelpIndex)))


    def __syncBrowserAction(self, visible):
        """
        Keep the Window > Browser menu entry checked as the browser is
        shown (it may be hidden otherwise than by this entry).
        """
        self.BrowserAction.setChecked(not self.dockWidgetBrowser.isHidden())


    def ui_initialize(self):
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        MainView.Instances.add(self)

        self.dockWidgetBrowser.setWidget(self.Browser)

        self.scrollArea = QScrollArea(self.frame)
        if hasattr(self, 'gridlayout1'):
            self.gridlayout1.addWidget(self.scrollArea,0,0,1,1)
            self.gridlayout1.setSpacing(0)
            self.gridlayout.addWidget(self.frame,0,0,1,1)
        else:
            self.gridLayout1.addWidget(self.scrollArea,0,0,1,1)
            self.gridLayout1.setSpacing(0)
            self.gridLayout.addWidget(self.frame,0,0,1,1)

        self.scrollArea.setWidgetResizable(True)
        self.__initPageHeader()
        self.scrollArea.setFrameShape(QFrame.Shape.StyledPanel)
        self.scrollArea.setFrameShadow(QFrame.Shadow.Raised)
        self.scrollArea.setFrameStyle(QFrame.Shape.NoFrame)

        # connections

        self.fileOpenAction.triggered.connect(self.fileOpen)
        self.caseNewAction.triggered.connect(self.caseNew)
        self.fileNewAction.triggered.connect(self.fileNew)
        self.menuRecent.aboutToShow.connect(self.updateRecentFileMenu)
        self.fileSaveAction.triggered.connect(self.fileSave)
        self.filePythonAction.triggered.connect(self.filePythonSave)
        self.fileSaveAsAction.triggered.connect(self.fileSaveAs)
        self.fileCloseAction.triggered.connect(self.close)
        self.fileQuitAction.triggered.connect(self.fileQuit)

        self.openDataEditorAction.triggered.connect(self.dataEditorOpen)
        self.openSrcEditorAction.triggered.connect(self.fileEditorOpen)
        self.openResultsFileAction.triggered.connect(self.fileViewerOpen)
        self.testUserCompilationAction.triggered.connect(self.testUserFilesCompilation)

        self.runOrSubmitAction.triggered.connect(self.runOrSubmit)
        self.__highlightRunButton()
        # Calling the following method adds text to toolbars, leading
        # to a taller toolbar. Do we want this, given thant we already
        # have text when hovering with the mouse ?
        # Maybe an optional user setting would be nice here.
        # self.__initToolbarTexts()

        self.editCouplingParametersAction.triggered.connect(self.editCouplingParams)

        self.openXtermAction.triggered.connect(self.openXterm)
        self.displayCaseAction.triggered.connect(self.displayCase)

        self.BrowserAction.toggled.connect(self.dockWidgetBrowserDisplay)
        self.dockWidgetBrowser.visibilityChanged.connect(self.__syncBrowserAction)
        # The browser is easily closed by mistake with the button of its
        # title bar, so it is only hidden from the Window menu.
        self.dockWidgetBrowser.setFeatures(
            QDockWidget.DockWidgetFeature.DockWidgetMovable
            | QDockWidget.DockWidgetFeature.DockWidgetFloatable)

        self.displayAboutAction.triggered.connect(self.displayAbout)
        self.backgroundColorAction.triggered.connect(self.setColor)
        self.actionFont.triggered.connect(self.setFontSize)
        self.RestoreStyleDefaults.triggered.connect(self.restoreStyleDefaults)

        # Theme menu — added dynamically
        try:
            from code_saturne.gui.base.QtGui import QAction as _QAction
        except ImportError:
            from code_saturne.gui.base.QtWidgets import QAction as _QAction
        self._themeMenu = self.menu_Window.addMenu("Theme")
        self.actionThemeDark = _QAction("Dark", self)
        self.actionThemeLight = _QAction("Light", self)
        self._themeMenu.addAction(self.actionThemeDark)
        self._themeMenu.addAction(self.actionThemeLight)
        self.actionThemeDark.triggered.connect(self.setThemeDark)
        self.actionThemeLight.triggered.connect(self.setThemeLight)

        self.displayLicenceAction.triggered.connect(self.displayLicence)

        # connection for page layout

        self.Browser.treeView.pressed.connect(self.displayNewPage)

        # Search of a setting (Ctrl+F)
        self.Browser.searchWidget.settingActivated.connect(self.openSetting)
        self.shortcutSearch = QShortcut(QKeySequence(QKeySequence.StandardKey.Find), self)
        self.shortcutSearch.activated.connect(self.slotSearchSetting)
        self.Browser.treeView.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.Browser.treeView.customContextMenuRequested.connect(self.slotContextMenuDoc)
        self.destroyed.connect(MainView.updateInstances)

        # Ctrl+C signal handler (allow to shutdown the GUI with Ctrl+C)

        signal.signal(signal.SIGINT, signal.SIG_DFL)

        self.resize(800, 700)

        # restore system settings

        settings = QSettings()

        try:
            # API 2
            if settings.value("RecentFiles", []) is not None:
                try:
                    recentFiles = settings.value("RecentFiles").toStringList()
                    self.recentFiles = []
                    for f in recentFiles:
                        self.recentFiles.append(str(f))
                except:
                    self.recentFiles = list(settings.value("RecentFiles", []))
            else:
                self.recentFiles = []
            self.restoreGeometry(settings.value("MainWindow/Geometry", QByteArray()))
            self.restoreState(settings.value("MainWindow/State", QByteArray()))
        except:
            # API 1
            self.recentFiles = settings.value("RecentFiles").toStringList()
            self.restoreGeometry(settings.value("MainWindow/Geometry").toByteArray())
            self.restoreState(settings.value("MainWindow/State").toByteArray())

        app = QCoreApplication.instance()
        try:
            themes_dir = os.path.join(self.package.get_dir("pkgdatadir"), "themes")
            _apply_cs_theme(app, themes_dir)
        except Exception:
            pass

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
                if font.fromString(str(f)):
                    self.setFont(font)
                    app.setFont(font)

        self.updateRecentFileMenu()
        QTimer.singleShot(0, self.loadInitialFile)

        self.statusbar.setSizeGripEnabled(False)
        self.statusbar.showMessage(self.tr("Ready"), 5000)
        self.actionRedo.setEnabled(False)
        self.actionUndo.setEnabled(False)


    def loadInitialFile(self):
        """
        Private method.

        Checks the opening mode (from command line).
        """
        log.debug("loadInitialFile -> %s" % self.cmd_case)

        # 1) new case
        if self.cmd_case == "new case":
            MainView.NextId += 1
            self.fileNew()
            self.dockWidgetBrowserDisplay(True)

        # 2) existing case

        elif self.cmd_case:
            try:
                self.loadFile(self.cmd_case)
                self.dockWidgetBrowserDisplay(True)
            except:
                raise


    def dockWidgetBrowserDisplay(self, bool=True):
        """
        Private slot.

        Show or hide the browser dock window.

        @type bool: C{True} or C{False}
        @param bool: if C{True}, shows the browser dock window
        """
        if bool:
            self.dockWidgetBrowser.show()
        else:
            self.dockWidgetBrowser.hide()


    def updateRecentFileMenu(self):
        """
        private method

        update the File menu with the recent files list
        """
        self.menuRecent.clear()

        if hasattr(self, 'case'):
            current = str(self.case['xmlfile'])
        else:
            current = ""

        recentFiles = []
        for f in self.recentFiles:
            if f != current and QFile.exists(f):
                recentFiles.append(f)

        if recentFiles:
            for i, f in enumerate(recentFiles):
                action = QAction(QIcon(get_cs_data_path()+"/icons/22x22/document-open.png"), "&%d %s" % (
                           i + 1, QFileInfo(f).fileName()), self)
                action.setData(f)
                action.triggered.connect(self.loadRecentFile)
                self.menuRecent.addAction(action)


    def addRecentFile(self, fname):
        """
        private method

        creates and update the list of the recent files

        @type fname: C{str}
        @param fname: filename to add in the recent files list
        """
        if fname is None:
            return
        if not fname in self.recentFiles:
            self.recentFiles.insert(0, str(fname))
            # The idea is to keep the first 8 elements of the
            # list. We could therefore replace the code above with:
            # self.recentFiles = self.recentFiles[:8]
            while len(self.recentFiles) > 9:
                try:
                    self.recentFiles.removeLast()
                except:
                    try:
                        self.recentFiles.pop()
                    except:
                        self.recentFiles.takeLast()


    def closeEvent(self, event):
        """
        public slot

        try to quit all the current MainWindow
        """
        if self.okToContinue():
            settings = QSettings()
            if self.recentFiles:
                recentFiles = self.recentFiles
            else:
                recentFiles = []

            settings.setValue("RecentFiles", recentFiles)
            settings.setValue("MainWindow/Geometry",
                              self.saveGeometry())
            settings.setValue("MainWindow/State",
                              self.saveState())

            event.accept()
            log.debug("closeEvent -> accept")

        else:
            event.ignore()
            log.debug("closeEvent -> ignore")


    def okToContinue(self):
        """
        private method

        ask for unsaved changes before quit

        @return: C{True} or C{False}
        """
        title = self.tr("Quit")
        msg   = self.tr("Save unsaved changes?")

        if hasattr(self, 'case'):
            log.debug("okToContinue -> %s" % self.case.isModified())

        if hasattr(self, 'case') and self.case.isModified():
            reply = QMessageBox.question(self,
                                         title,
                                         msg,
                                         QMessageBox.StandardButton.Yes|
                                         QMessageBox.StandardButton.No|
                                         QMessageBox.StandardButton.Cancel)
            if reply == QMessageBox.StandardButton.Cancel:
                return False
            elif reply == QMessageBox.StandardButton.Yes:
                self.fileSave()

        return True


    def fileQuit(self):
        """
        Public slot.

        try to quit all window
        """
        QApplication.closeAllWindows()


    def fileNew(self):
        """
        Public slot.

        create new code_saturne case
        """
        if not hasattr(self, 'case'):
            self.case = QtCase.QtCase(package=self.package)
            self.case.root()['version'] = self.XML_DOC_VERSION
            self.initCase()

            self.Browser.configureTree(self.case)
            self.dockWidgetBrowserDisplay(True)

            self.case['salome'] = self.salome
            self.scrollArea.setWidget(self.displayFirstPage())
            self.case['saved'] = "yes"

            self.case.undo_signal.connect(self.slotUndoRedoView)
        else:
            MainView(cmd_package=self.package, cmd_case="new case").show()
        self.updateTitleBar()


    def caseNew(self):
        """
        Public slot.

        create new code_saturne case
        """
        path = str(QDir.currentPath())
        if hasattr(self, 'case') and self.case['xmlfile']:
            path = os.path.dirname(self.case['xmlfile'])
            path = os.path.split(path)[0]  # case directory
            path = os.path.split(path)[0]  # parent directory
        dialog = NewCaseDialogView(self, self.package, path)
        if dialog.exec():
            if not hasattr(self, 'case'):
                self.fileNew()
            else:
                new_view = MainView(cmd_package=self.package, cmd_case="setup.xml")
                new_view.show()


    def fileAlreadyLoaded(self, f):
        """
        private method

        check if the file to load is not already loaded

        @type fname: C{str}
        @param fname: file name to load
        @return: C{True} or C{False}
        """
        for win in MainView.Instances:
            if isAlive(win) and hasattr(win, 'case') \
               and win.case['xmlfile'] == f:
                win.activateWindow()
                win.raise_()
                return True
        return False


    def loadRecentFile(self, file_name=None):
        """
        private slot

        reload an existing recent file

        @type fname: C{str}
        @param fname: file name to load
        """
        # reload  from File menu
        if file_name is None:
            action = self.sender()
            if isinstance(action, QAction):
                file_name = unicode(action.data().toString())
                if not self.okToContinue():
                    return
            else:
                return

        # check if the file to load is not already loaded
        if hasattr(self, 'case'):
            if not self.fileAlreadyLoaded(file_name):
                MainView(cmd_package=self.package, cmd_case = file_name).show()
        else:
            self.loadFile(file_name)


    def loadingAborted(self, msg, fn):
        """Show a message window dialog.
        Delete the case if it is already loaded, but non conformal.

        @param msg text to display in the popup window
        @param fn name of the file pf parameters
        """
        msg += self.tr("\n\nThe loading of %s is aborted." % fn)
        title = self.tr("File of parameters reading error")

        QMessageBox.critical(self, title, msg)

        if hasattr(self, 'case'):
            delattr(self, 'case')

    def loadFile(self, file_name=None):
        """
        Private method

        Load an existing file.

        @type fname: C{str}
        @param fname: file name to load
        """
        file_name = os.path.abspath(str(file_name))
        fn = os.path.basename(file_name)
        log.debug("loadFile -> %s" % file_name)

        # XML syntax checker

        msg =  XMLengine.xmlChecker(file_name)
        if msg:
            self.loadingAborted(msg, fn)
            return

        # Instantiate a new case
        try:
            self.case = QtCase.QtCase(package=self.package, file_name=file_name)
        except:
            msg = self.tr("This file is not in accordance with XML specifications.")
            self.loadingAborted(msg, fn)
            return

        # Check if legacy conjugate heat transfer node is present. If so, display warning.
        node_cht = self.case.xmlGetNode("conjugate_heat_transfer")
        deprecated_couplings = []
        if node_cht != None:
            node_ext = node_cht.xmlGetChildNode("external_coupling")
            if node_ext != None:
                deprecated_couplings += node_ext.xmlGetChildNodeList("syrthes")
        if deprecated_couplings != []:
            # Write a file containing previous definitions
            syrlog = open("deprecated_syrthes_coupling_data.txt", "w")
            syrlog.write("SYRTHES INSTANCE | SELECTION CRITERIA;\n")
            syrlog.write("-------------------------------------\n")
            _pad = len("SYRTHES INSTANCE ")
            for n in deprecated_couplings:
                _sname = n.xmlGetChildString("syrthes_name")
                if not _sname:
                    _sname = "undefined"
                _scrit = n.xmlGetChildString("selection_criteria")
                syrlog.write("%s| %s\n" % (_sname.ljust(_pad), _scrit))
            syrlog.close()

            # Print warning message
            title = "Warning"
            msg = "Old XML format detected for external conjugate heat transfer coupling.\n\n"
            msg += "This XML should still be valid to launch a code_saturne computation outside of the GUI," \
                   "but is not maintained anymore.\n"
            msg += "Old definitions are removed from the XML file and are stored in the "
            msg += "DATA folder within the 'deprecated_syrthes_coupling_data.txt file'.\n"
            msg += "Please fill in the coupling information again."
            QMessageBox.warning(self, title, msg)

            # Delete old definitions which are now stored in the syrlog file
            for n in deprecated_couplings:
                n.xmlRemoveNode()

        # Cleaning the '\n' and '\t' from file_name (except in formula)
        self.case.xmlCleanAllBlank(self.case.xmlRootNode())

        # we determine if we are in calculation mode when we open an xml file
        mdl = ScriptRunningModel(self.case)
        self.case['run_type'] = getRunType(self.case)

        msg = self.initCase()

        # All checks are fine, wan can continue...

        self.addRecentFile(fn)
        self.Browser.configureTree(self.case)
        self.dockWidgetBrowserDisplay(True)

        self.case['salome'] = self.salome

        # Update the case and the StudyIdBar
        self.case['xmlfile'] = file_name

        msg = self.tr("Loaded: %s" % fn)
        self.statusbar.showMessage(msg, 2000)

        self.scrollArea.setWidget(self.displayFirstPage())

        self.case['saved'] = "yes"

        run_conf_path = os.path.join(self.case['data_path'], 'run.cfg')
        self.case['job_model'] = BatchRunningModel(path=run_conf_path,
                                                   pkg=self.package,
                                                   import_legacy=True)

        # Update the Tree Navigator layout

        self.case.undo_signal.connect(self.slotUndoRedoView)

        self.updateTitleBar()


    def updateTitleBar(self):
        """
        Update Icon, Window Title Name and package name.
        """
        try:
            icondir = os.path.join(self.package.get_dir("pkgdatadir"), "images")
        except Exception:
            icondir = os.path.dirname(os.path.abspath(__file__))

        title = ""

        file_name = ''
        datadir = ''
        if hasattr(self, 'case'):
            file_name = self.case['xmlfile']
            if file_name:
                file_name = os.path.basename(file_name)
                datadir = os.path.split(file_name)[0]
            else:
                file_name = '<new parameters set>'
        if not datadir:
            datadir = os.getcwd()
        (casedir, data) = os.path.split(datadir)
        if data != 'DATA': # inconsistent parameters location.
            casedir = ''
        case_name = os.path.basename(casedir)

        if case_name:
            title += case_name + ' : '
        if file_name:
            title += file_name + ' - '

        if hasattr(self, 'case'):
            package = self.case['package']
        else:
            package = self.package

        title += self.tr(package.name)

        module_name = 'code_saturne'
        if hasattr(self, 'case'):
            module_name = self.case.module_name()

        icon = QIcon(QPixmap(os.path.join(icondir, "logo_salome_cfd.png")))
        self.setWindowIcon(icon)
        self.setWindowTitle(title)


    def fileOpen(self):
        """
        public slot

        open an existing file
        """
        msg = self.tr("Opening an existing case.")
        self.statusbar.showMessage(msg, 2000)

        title = self.tr("Open existing file.")

        if hasattr(self, 'case') and os.path.isdir(self.case['data_path']):
            path = self.case['data_path']
        else:
            path = os.getcwd()
            dataPath = os.path.join(path, "..", "DATA")
            if os.path.isdir(dataPath): path = dataPath

        filetypes = self.tr(self.package.code_name) + self.tr(" GUI files (*.xml);;""All Files (*)")

        file_name, _selfilter = getopenfilename(self, title, path, filetypes)

        if not file_name:
            msg = self.tr("Loading aborted")
            self.statusbar.showMessage(msg, 2000)
            file_name = None
            return
        else:
            file_name = str(file_name)
            log.debug("fileOpen -> %s" % file_name)

        if hasattr(self, 'case'):
            if not self.fileAlreadyLoaded(file_name):
                MainView(cmd_package=self.package, cmd_case = file_name).show()
        else:
            self.loadFile(file_name)

        self.statusbar.clearMessage()


    def dataEditorOpen(self):
        """
        public
        open a text file
        """

        from code_saturne.gui.base.QFileEditor import QFileEditor

        # We do several checks:
        # - Has a case structure been initialized ?
        # - Does the xml file exists ?
        # - Is the xml file within a DATA folder ?
        #
        # Only if all of these tests are passed do we open the file editor.
        datadir = None
        if hasattr(self, 'case'):
            datadir = os.path.join(self.case['case_path'], 'DATA')

        if not datadir:
            title = self.tr("Warning")
            msg   = self.tr("You can only manage data files inside a case directory.")
            QMessageBox.warning(self, title, msg)
            return

        reference_dir = os.path.join(self.package.get_dir("pkgdatadir"),
                                     'data',
                                     'user')
        fileEditor = QFileEditor(parent=self,
                                 case_dir=datadir,
                                 reference_dir=reference_dir,
                                 noOpen=True)
        fileEditor.show()


    def fileEditorOpen(self):
        """
        public
        open a text file
        """

        from code_saturne.gui.base.QFileEditor import QFileEditor

        # We do several checks:
        # - Has a case structure been initialized ?
        # - Does the xml file exists ?
        # - Is the xml file within a DATA folder ?
        #
        # Only if all of these tests are passed do we open the file editor.
        open_editor = True
        if not hasattr(self, 'case'):
            open_editor = False
        else:
            if not hasattr(self, 'IdPthMdl'):
                self.IdPthMdl = IdentityAndPathesModel(self.case)
            fic = self.IdPthMdl.getXmlFileName()
            if not fic:
                open_editor = False
            else:
                file_dir = os.path.split(fic)[0]
                if file_dir:
                    if not os.path.basename(file_dir) == "DATA":
                        open_editor = False

        if not open_editor:
            title = self.tr("Warning")
            msg   = self.tr("You can only manage user files for a "\
                            "code_saturne case with an xml file.")
            QMessageBox.warning(self, title, msg)
            return

        reference_dir = os.path.join(self.package.get_dir("pkgdatadir"), 'user_sources')
        fileEditor = QFileEditor(parent=self,
                                 case_dir=self.case['case_path']+'/SRC',
                                 reference_dir=reference_dir,
                                 noOpen=True)
        fileEditor.show()


    def fileViewerOpen(self):
        """
        public
        open a text file
        """

        from code_saturne.gui.base.QFileEditor import QFileEditor

        # We do several checks:
        # - Has a case structure been initialized ?
        # - Does the xml file exists ?
        # - Is the xml file within a DATA folder ?
        #
        # Only if all of these tests are passed do we open the file editor.
        open_viewer = True
        if not hasattr(self, 'case'):
            open_viewer = False
        else:
            if not hasattr(self, 'IdPthMdl'):
                self.IdPthMdl = IdentityAndPathesModel(self.case)
            fic = self.IdPthMdl.getXmlFileName()
            if not fic:
                open_viewer = False
            else:
                file_dir = os.path.split(fic)[0]
                if file_dir:
                    if not os.path.basename(file_dir) == "DATA":
                        open_viewer = False

        if not open_viewer:
            title = self.tr("Warning")
            msg   = self.tr("You can only view log files for a "\
                            "code_saturne case with an xml file.")
            QMessageBox.warning(self, title, msg)
            return

        fileViewer = QFileEditor(parent=self,
                                 case_dir=self.case['case_path']+'/RESU',
                                 readOnly=True,
                                 noOpen=True,
                                 useHighlight=False)
        fileViewer.show()



    def testUserFilesCompilation(self):
        """
        public slot
        test the compilation for the files within the SRC sub-folder
        """

        if not hasattr(self, 'case'):
            return

        test_title = "Compilation test"

        ori_dir = os.getcwd()
        src_dir = self.case['case_path'] + '/SRC'

        if not os.path.exists(src_dir):
            msg  = "You are not in a CASE structure.\n"
            msg += "Compilation aborted.\n"
            QMessageBox.warning(self, self.tr(test_title), msg)
            return

        os.chdir(src_dir)

        # Check if there are any user files within the SRC folder
        from glob import glob
        usr_files = glob("*.c") + glob("*.cxx") + glob("*.f90") + glob("*.cpp")

        if len(usr_files) > 0:
            from code_saturne.base import cs_compile
            from code_saturne.gui.base.QFileEditor import QExpandingMessageBox
            box = QExpandingMessageBox()

            out = open('comp.out', 'w')
            err = open('comp.err', 'w')

            solver = "cs_solver" + self.package.config.exeext
            if self.case.module_name() == 'neptune_cfd':
                solver = "nc_solver" + self.package.config.exeext

            state = cs_compile.compile_and_link(self.case['package'],
                                                solver,
                                                src_dir,
                                                destdir=None,
                                                stdout=out,
                                                stderr=err)

            out.close()
            err.close()

            errors = open('comp.err', 'r').readlines()

            n_errors = 0
            if state == 0:
                box.setIcon(QMessageBox.Icon.Information)
                msg = "User functions compilation succeeded."
                if len(errors) > 0:
                    msg += '\n'
                    msg += 'Warnings were found:'
                    msg += '\n'
            else:
                box.setIcon(QMessageBox.Icon.Critical)
                msg = 'User functions compilation failed with the following errors:\n'

            box.setText(msg)
            box.setWindowTitle(self.tr(test_title))

            if len(errors) > 0:
                warnings = ''
                for line in errors:
                    warnings += line
                box.setDetailedText(warnings)

            box.exec()
        else:
            msg = "There are no user files inside the SRC subfolder."
            QMessageBox.information(self, self.tr(test_title), msg)


        # Cleanup
        if os.path.exists('comp.out'):
            os.remove('comp.out')
        if os.path.exists('comp.err'):
            os.remove('comp.err')

        os.chdir(ori_dir)

        return


    def openXterm(self):
        """
        public slot

        open an xterm window
        """
        if sys.platform.startswith("win"):
            cmd = "start cmd"
        else:
            if hasattr(self, 'case'):
                cmd = "cd  " + self.case['case_path'] + " && xterm -sb &"
            else:
                cmd = "xterm -sb &"

        p = subprocess.Popen(cmd,
                             shell=True,
                             stdout=subprocess.PIPE,
                             stderr=subprocess.PIPE,
                             universal_newlines=True)


    def displayCase(self):
        """
        public slot

        print the case (xml file) on the current terminal
        """
        if hasattr(self, 'case'):
            dialog = XMLEditorView(self, self.case)
            dialog.show()


    def fileSave(self):
        """
        public slot

        save the current case
        """

        log.debug("fileSave()")

        if not hasattr(self, 'case'):
            return

        file_name = self.case['xmlfile']
        log.debug("fileSave(): %s" % file_name)
        if not file_name:
            default_name = os.path.join(os.getcwd(), "setup.xml")
            if os.path.exists(default_name) or os.path.islink(default_name):
                self.fileSaveAs()
                return
            else:
                self.case['xmlfile'] = default_name
                file_name = default_name

        log.debug("fileSave(): %s" % os.path.dirname(file_name))
        log.debug("fileSave(): %s" % os.access(os.path.dirname(file_name), os.W_OK))
        if not os.access(os.path.dirname(file_name), os.W_OK):
            title = self.tr("Save error")
            msg   = self.tr("Failed to write %s " % file_name)
            QMessageBox.critical(self, title, msg)
            msg = self.tr("Saving aborted")
            self.statusbar.showMessage(msg, 2000)
            return

        self.updateTitleBar()
        self.case.xmlSaveDocument()
        self.jobFileSave()

        # force to blank after save
        self.case['saved'] = 'yes'
        self.case['undo'] = []
        self.case['redo'] = []

        self.slotUndoRedoView()

        log.debug("fileSave(): ok")

        msg = self.tr("%s saved" % file_name)
        self.statusbar.showMessage(msg, 2000)


    def fileSaveAs(self):
        """
        public slot

        save the current case with a new name
        """
        log.debug("fileSaveAs()")

        if hasattr(self,'case'):
            filetypes = self.tr(self.package.code_name) + self.tr(" GUI files (*.xml);;""All Files (*)")
            fname, _selfilter = getsavefilename(self,
                                                self.tr("Save File As"),
                                                self.case['data_path'],
                                                filetypes)

            if fname:
                f = str(fname)
                self.case['xmlfile'] = f
                self.addRecentFile(f)
                self.fileSave()
                self.updateTitleBar()
                self.case.xmlSaveDocument()
                self.jobFileSave()
                self.updateTitleBar()

                # force to blank after save
                self.case['undo'] = []
                self.case['redo'] = []

                self.slotUndoRedoView()

            else:
                msg = self.tr("Saving aborted")
                self.statusbar.showMessage(msg, 2000)


    def filePythonSave(self):
        """
        public slot

        dump python for the current case
        """
        log.debug("filePythonSave()")

        if not hasattr(self, 'case'):
            return

        file_name = self.case['pythonfile']
        log.debug("filePythonSave(): %s" % file_name)
        if not file_name:
            self.filePythonSaveAs()
            return

        log.debug("fileSave(): %s" % os.path.dirname(file_name))
        log.debug("fileSave(): %s" % os.access(os.path.dirname(file_name), os.W_OK))
        if not os.access(os.path.dirname(file_name), os.W_OK):
            title = self.tr("Save error")
            msg   = self.tr("Failed to write %s " % file_name)
            QMessageBox.critical(self, title, msg)
            msg = self.tr("Saving aborted")
            self.statusbar.showMessage(msg, 2000)
            return

        self.case.pythonSaveDocument()

        log.debug("filePythonSave(): ok")

        msg = self.tr("%s saved" % file_name)
        self.statusbar.showMessage(msg, 2000)


    def filePythonSaveAs(self):
        """
        public slot

        save the current case with a new name
        """
        log.debug("filePythonSaveAs()")

        if hasattr(self,'case'):
            filetypes = self.tr(self.package.code_name) + self.tr(" python files (*.py);;""All Files (*)")
            fname, _selfilter = getsavefilename(self,
                                                self.tr("Save Python File As"),
                                                self.case['data_path'],
                                                filetypes)

            if fname:
                f = str(fname)
                self.case['pythonfile'] = f
                self.case.pythonSaveDocument()
            else:
                msg = self.tr("Saving aborted")
                self.statusbar.showMessage(msg, 2000)


    def displayManual(self, pkg, manual, reader = None):
        """
        private method

        open a manual
        """
        argv_info = ['--guide']
        argv_info.append(manual)
        cs_info.main(argv_info, pkg)


    def initializeBatchRunningWindow(self):
        """
        initializes variables concerning the display of batchrunning
        """
        self.IdPthMdl = IdentityAndPathesModel(self.case)
        fic = self.IdPthMdl.getXmlFileName()

        if not fic:
            file_name = os.getcwd()
            if os.path.basename(f) == 'DATA': file_name = os.path.dirname(file_name)
            self.IdPthMdl.setCasePath(file_name)
        else:
            file_dir = os.path.split(fic)[0]
            if file_dir:
                self.IdPthMdl.setCasePath(os.path.split(file_dir)[0])
                if not os.path.basename(file_dir) == 'DATA':
                    self.IdPthMdl.setCasePath(file_dir)
            else:
                file_dir = os.path.split(os.getcwd())[0]
                self.IdPthMdl.setCasePath(file_dir)

        for p, rep in [('data_path',     'DATA'),
                       ('resu_path',     'RESU'),
                       ('user_src_path', 'SRC')]:
            self.IdPthMdl.setPathI(p, os.path.join(file_dir, rep))
        self.IdPthMdl.setRelevantSubdir("yes", "")

        self.IdPthMdl.setPathI('mesh_path',
                               os.path.join(os.path.abspath(os.path.split(file_dir)[0],
                                                            'MESH')))
        del IdentityAndPathesModel

        self.updateTitleBar()


    @Slot()
    def jobFileSave(self):
        """
        public slot

        save the current case
        """
        log.debug("jobFileSave()")

        if not hasattr(self, 'case'):
            return

        if not self.case['job_model']:
            return

        run_conf_path = os.path.join(self.case['data_path'], 'run.cfg')
        parameters = os.path.basename(self.case['xmlfile'])

        self.case['job_model'].save(run_conf_path, parameters)


    def runOrSubmit(self):
        """
        public slot

        print the case (xml file) on the current terminal
        """
        if hasattr(self, 'case'):
            dialog = BatchRunningDialogView(self, self.case)
            dialog.show()


    def editCouplingParams(self):
        """
        """

        open_editor = True
        if not hasattr(self, 'case'):
            open_editor = False
        else:
            if not hasattr(self, 'IdPthMdl'):
                self.IdPthMdl = IdentityAndPathesModel(self.case)

            fic = self.IdPthMdl.getXmlFileName()
            if not fic:
                open_editor = False
            else:
                file_dir = os.path.split(fic)[0]
                if file_dir:
                    if not os.path.basename(file_dir) == "DATA":
                        open_editor = False

        if not open_editor:
            title = self.tr("Warning")
            msg   = self.tr("You can only manage coupling parameters inside "\
                            "the run.cfg if you are editing a code_saturne "\
                            "case. Otherwise launch code_saturne cplgui run.cfg")

            QMessageBox.warning(self, title, msg)
            return

        studydir = os.path.split(os.path.split(file_dir)[0])[0]
        if studydir:
            if not os.path.isfile(os.path.join(studydir, "run.cfg")):
                open_editor = False
        else:
            open_editor = False

        if not open_editor:
            title = self.tr("Warning")
            msg   = self.tr("Could not find a top-level (coupling) run.cfg file")
            QMessageBox.warning(self, title, msg)
            return

        path_to_cfg = os.path.join(studydir, "run.cfg")

        from code_saturne.gui.base.QCouplingEditorView import QCouplingEditor

        couplingEditor = QCouplingEditor(parent=self,
                                         cfgfile=path_to_cfg)

        couplingEditor.show()



    def runOTMode(self):
        """
        public slot

        CFD to OpenTURNS mode
        """
        # Test if pydefx is available for the OpenTURNS coupling.
        # Needed for Salome 9.3
        try:
            from pydefx import Parameters
        except:
            ydefx_root=os.environ['YDEFX_ROOT_DIR']
            sys.path.insert(0, os.path.join(ydefx_root, 'lib/salome'))
            sys.path.insert(0, os.path.join(ydefx_root, 'lib/python3.6/site-packages/salome'))

        if hasattr(self, 'case'):
            dialog = OpenTurnsDialogView(self, self.case)
            dialog.show()


    def displayNewPage(self, index):
        """
        private slot

        display a new page when the Browser send the order

        @type index: C{QModelIndex}
        @param index: index of the item in the C{QTreeView} clicked in the browser
        """

        # stop if the entry is a folder or a file

        # warning and stop if is no case
        if not hasattr(self, 'case'):
            log.debug("displayNewPage(): no attr. 'case', return ")

            msg = self.tr("You have to create a new case or load\n"\
                          "an existing case before selecting an item")
            w = QMessageBox(self)
            w.information(self,
                          self.tr("Warning"),
                          msg)
            return

        self.page = self.Browser.display(self,
                                         self.case,
                                         self.statusbar,
                                         self.Browser)

        if self.page is not None:
            self.scrollArea.setWidget(self.page)

        else:
            log.debug("displayNewPage() self.page is None")
            raise

        # Auto expand nodes in the Browser view when clicked
        self.Browser.treeView.setExpanded(index, True)

        self._updatePageHeader(index)


    def slotSearchSetting(self):
        """
        public slot

        give the focus to the search of a setting, above the browser
        """
        self.dockWidgetBrowser.show()
        self.Browser.searchWidget.startSearch()


    def openSetting(self, entry):
        """
        public slot

        open the page of a setting found by the search, and show it

        @type entry: C{SettingEntry}
        @param entry: setting found by the search
        """
        if not hasattr(self, 'case'):
            return

        index = self.Browser.pageIndex(entry.page, entry.zone)
        if index is None:
            msg = self.tr("The page \"%s\" is not used with the current settings.")
            showPageMessage(self, msg % entry.page, 'information')
            return

        parent = self.Browser.model.parent(index)
        while parent.isValid():
            self.Browser.treeView.expand(parent)
            parent = self.Browser.model.parent(parent)
        self.Browser.treeView.setCurrentIndex(index)
        self.Browser.treeView.scrollTo(index)
        self.displayNewPage(index)

        # The page is laid out by the event loop before being shown
        QTimer.singleShot(0, lambda: self.__revealSetting(entry))


    def __revealSetting(self, entry):
        if self.page is None:
            return
        if not revealSetting(self.page, entry, self.scrollArea):
            msg = self.tr("\"%s\" is not shown with the current choices of this page.")
            showPageMessage(self.page, msg % entry.text, 'information')


    def saveUserFormulaInC(self):
        """
        Save user defined laws with MEI to C functions
        """
        state = 0
        if self.case['run_type'] == 'standard':
            mci = meg_to_c_interpreter(self.case)

            mci_state = mci.save_all_functions()

            state = mci_state['state']

            if state == -1:
                msg = ''
                title = self.tr("Save error")
                msg = "Expressions are missing !\n"
                for i, d in enumerate(mci_state['exps']):
                    msg += "(%d/%d) %s %s is not provided or zone %s\n" % (i+1, mci_state['nexps'], d['var'], d['func'], d['zone'])
                QMessageBox.critical(self, title, msg)
                msg = self.tr("Saving aborted")
                self.statusbar.showMessage(msg, 2000)

            if state == 1:
                title = self.tr("Warning!")
                msg  = "You are within a RESU folder!\n"
                msg += "The xml file was saved, as the cs_meg C functions "
                msg += "for mathematical expressions.\n"
                msg += "The C functions are hence different from those in "
                msg += "your DATA folder!\n"
                err_msg = self.tr(msg)
                QMessageBox.warning(self, title, err_msg)
                msg = self.tr("Saving was done within a RESU folder and not in CASE.")
                self.statusbar.showMessage(msg, 2000)
                self.updateTitleBar()


        return state


    def displayAbout(self, icon_path=None):
        """
        public slot

        the About dialog window shows:
         - title
         - version
         - contact
        """
        msg = "<html><head/><body>\n" + \
              "<p><b>" + self.package.code_name.lower() + "</b></p>\n" + \
              "<p><b>version: " + self.package.version_full + "</b></p>\n\n" + \
              "<p>For information about this application please contact<br/>\n" +\
              self.package.bugreport + "</p>\n" + \
              "<p>Please visit our site:<br/>\n" + \
              "<a href=https://code-saturne.org><span>https://code-saturne.org</span></a><br/></p>\n"

        msg += "<table>\n" + \
               "<tr><th align=\"left\"> Component <th align=\"left\"> Version </tr>\n"

        msg += "<tr><td> Python </td><td>" + sys.version.split(' ')[0] + "</td></tr>\n"
        if QT_API == "PYSIDE6":
            from PySide6.QtCore import __version__ as qt_version
            from PySide6 import __version__ as pyside_version
            msg += "<tr><td> PySide </td><td>" + pyside_version + "</td></tr>\n"
            msg += "<tr><td> Qt </td><td>" + qt_version + "</td></tr>\n"
        elif QT_API in ("PYQT6", "PYQT5"):
            msg += "<tr><td> PyQt </td><td>" + PYQT_VERSION_STR + "</td></tr>\n"
            msg += "<tr><td> Qt </td><td>" + QT_VERSION_STR + "</td></tr>\n"

        d = self.package.config.compiler_versions
        compiler_names = {'C compiler': 'cc_version',
                          'C++ compiler': 'cxx_version',
                          'Fortran compiler': 'fc_version',
                          'CUDA compiler': 'nvcc_version',
                          'HIP compiler': 'hipcc_version'}
        for name in compiler_names.keys():
            k = compiler_names[name]
            v = d.get(k)
            if v:
                msg += "<tr><td>" + name + "</td><td>" + v + "</td></tr>\n"

        msg += "</table>\n" + \
               "</body></html>"

        # Resolve logo icon
        pixmap = QPixmap()
        if icon_path and os.path.isfile(icon_path):
            pixmap = QPixmap(icon_path)

        if pixmap.isNull():
            #base_dir = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
            #candidates = [
            #    os.path.join(base_dir, "gui", "data", "icons", "code_saturne_logo.png"),
            #]
            if hasattr(self, 'package') and self.package:
                p = os.path.join(self.package.get_dir("pkgdatadir"),
                                 "images",
                                 "code_saturne_logo.png")
                if os.path.isfile(p):
                    pixmap = QPixmap(p)

        if pixmap.isNull():
            pixmap = QPixmap(":/data/icons/code_saturne_logo.png")

        title = self.tr("About ") + self.package.name
        dialog = AboutDialog(self, title=title, msg=msg, pixmap=pixmap)
        dialog.exec()


    def displayLicence(self):
        """
        public slot

        GNU GPL license dialog window
        """
        QMessageBox.about(self, self.package.code_name,
                          cs_info.licence_text)


    def displayConfig(self):
        """
        public slot

        configuration information window
        """
        QMessageBox.about(self, self.package.code_name, "see config.py") # TODO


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


    def setThemeDark(self):
        """
        Switch to dark theme.
        """
        try:
            app = QCoreApplication.instance()
            themes_dir = os.path.join(self.package.get_dir("pkgdatadir"), "themes")
            _apply_cs_theme(app, themes_dir, 'dark')
        except Exception:
            pass

    def setThemeLight(self):
        """
        Switch to light theme.
        """
        try:
            app = QCoreApplication.instance()
            themes_dir = os.path.join(self.package.get_dir("pkgdatadir"), "themes")
            _apply_cs_theme(app, themes_dir, 'light')
        except Exception:
            pass

    def restoreStyleDefaults(self):
        """
        public slot

        Restore default style.
        """

        descr = """Restore default color, font, and theme ?
(theme will only be restored at next restart of this GUI)."""

        reply = QMessageBox.question(self, "Restore defaults",
                                     descr,
                                     QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No)
        if reply == QMessageBox.StandardButton.Yes:
            app = QCoreApplication.instance()
            if self.palette_default:
                app.setPalette(self.palette_default)
            if self.font_default:
                self.setFont(self.font_default)
                app.setFont(self.font_default)
            settings = QSettings()
            settings.remove("MainWindow/Color")
            settings.remove("MainWindow/Font")
            settings.remove("MainWindow/Theme")

    def tr(self, text):
        """
        private method

        translation

        @param text: text to translate
        @return: translated text
        """
        return QCoreApplication.translate('MainView', text)

#-------------------------------------------------------------------------------
# Main Window for code_saturne
#-------------------------------------------------------------------------------

class MainViewSaturne(QMainWindow, Ui_MainForm, MainView):

    def __new__(cls, cmd_package = None, cmd_case = "", cmd_salome = None):
        return super(MainViewSaturne, cls). __new__(cls, cmd_package, cmd_case, cmd_salome)


    def __init__(self,
                 cmd_package      = None,
                 cmd_case         = "",
                 cmd_salome       = None):
        """
        Initializes a Main Window for a new document:
          1. finish the Main Window layout
          2. connection between signal and slot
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

        self.cmd_case    = cmd_case
        self.salome      = cmd_salome
        self.package     = cmd_package

        self.XML_DOC_VERSION = XML_DOC_VERSION

        self.Browser = BrowserView(self)
        self.ui_initialize()

        # code_saturne doc
        self.displayCSHTMLAction.triggered.connect(self.displayCSHTML)
        self.displayCSTheoryAction.triggered.connect(self.displayCSTheory)

        # NCFD doc
        self.displayNCDoxygenAction.triggered.connect(self.displayNCDoxygen)
        self.displayNCManualAction.triggered.connect(self.displayNCManual)
        self.displayNCTheoryAction.triggered.connect(self.displayNCTheory)
        self.displayNCTutorialAction.triggered.connect(self.displayNCTutorial)

        self.actionUndo.triggered.connect(self.slotUndo)
        self.actionRedo.triggered.connect(self.slotRedo)

        docdir = self.package.get_dir('docdir')

        # code_saturne doc
        ddcs = os.path.join(docdir, '../code_saturne')
        if os.path.isdir(ddcs):
            liste = os.listdir(ddcs)
        else:
            liste = []

        if 'doxygen' not in liste:
            self.displayCSHTMLAction.setEnabled(False)
        if 'theory.pdf' not in liste:
            self.displayCSTheoryAction.setEnabled(False)

        # NCFD doc
        ddnc = os.path.join(docdir, '../neptune_cfd')
        if os.path.isdir(ddnc):
            liste = os.listdir(ddnc)
        else:
            liste = []

        if 'user.pdf' not in liste:
            self.displayNCManualAction.setEnabled(False)
        if 'tutorial.pdf' not in liste:
            self.displayNCTutorialAction.setEnabled(False)
        if 'theory.pdf' not in liste:
            self.displayNCTheoryAction.setEnabled(False)
        if 'doxygen' not in liste:
            self.displayNCDoxygenAction.setEnabled(False)

        self.updateTitleBar()


    def initCase(self):
        """
        Initializes the new case with default xml nodes.
        If previous case, just check if all mandatory nodes exist.
        """

        prepro_only = self.case['run_type'] != 'standard'
        from code_saturne.base.cs_package import package as cs_package
        if self.case.xmlRootNode().tagName == "NEPTUNE_CFD_GUI" :
            self.package = cs_package(name = "neptune_cfd")
            return XMLinitNeptune(self.case).initialize(prepro_only)
        elif self.case.xmlRootNode().tagName == "Code_Saturne_GUI" :
            self.package = cs_package()
            return XMLinit(self.case).initialize(prepro_only)


    def displayFirstPage(self):
        """
        Display the first page if a file of parameters (new or previous) is loaded
        """
        self.case['current_tab'] = 0
        self.case['current_index'] = None
        index = self.Browser.pageIndex(page_tr('Calculation environment'))
        if index is not None:
            self._updatePageHeader(index)
        return displaySelectedPage('Calculation environment',
                                   self,
                                   self.case,
                                   stbar=self.statusbar,
                                   tree=self.Browser)


    def displayCSHTML(self):
        """
        public slot

        open the quick doxygen for code_saturne
        """
        if self.package.name == 'code_saturne':
            self.displayManual(self.package, 'Doxygen')
        else:
            from code_saturne.base.cs_package import package as cs_package
            pkg = cs_package()
            self.displayManual(pkg, 'Doxygen')


    def displayCSTheory(self):
        """
        public slot

        open the theory and programmer's guide
        """
        if self.package.name == 'code_saturne':
            self.displayManual(self.package, 'theory')
        else:
            from code_saturne.base.cs_package import package as cs_package
            pkg = cs_package()
            self.displayManual(pkg, 'theory')


    def displayNCManual(self):
        """
        public slot

        open the user manual
        """
        from code_saturne.base.cs_package import package as cs_package
        pkg = cs_package(name = 'neptune_cfd')
        self.displayManual(pkg, 'user')


    def displayNCTutorial(self):
        """
        public slot

        open the user manual
        """
        from code_saturne.base.cs_package import package as cs_package
        pkg = cs_package(name = 'neptune_cfd')
        self.displayManual(pkg, 'tutorial')


    def displayNCTheory(self):
        """
        public slot

        open the user manual
        """
        from code_saturne.base.cs_package import package as cs_package
        pkg = cs_package(name = 'neptune_cfd')
        self.displayManual(pkg, 'theory')


    def displayNCDoxygen(self):
        """
        public slot

        open the user manual
        """
        from code_saturne.base.cs_package import package as cs_package
        pkg = cs_package(name = 'neptune_cfd')
        self.displayManual(pkg, 'Doxygen')



    _BASE_URL = "https://code-saturne.org/doc/code_saturne-9.2"

    _DOC_URLS = {
        "Calculation environment"        : _BASE_URL + "/cs_ug_base_setup.html",
        "Mesh"                           : _BASE_URL + "/cs_ug_mesh_prepare.html",
        "Preprocessing"                  : _BASE_URL + "/cs_ug_mesh_prepare.html",
        "Volume zones"                   : _BASE_URL + "/cs_ug_mesh_select_c.html",
        "Boundary zones"                 : _BASE_URL + "/cs_ug_mesh_select_c.html",
        "Calculation features"           : _BASE_URL + "/cs_ug_advanced_setup.html",
        "Turbulence models"              : _BASE_URL + "/cs_ug_advanced_setup.html",
        "Thermal model"                  : _BASE_URL + "/cs_ug_advanced_setup.html",
        "Atmospheric flows"              : _BASE_URL + "/advanced_atmospheric.html",
        "Electrical models"              : _BASE_URL + "/advanced_electric_arcs.html",
        "Gas combustion"                 : _BASE_URL + "/advanced_coal_and_gas_combution.html",
        "Pulverized fuel combustion"     : _BASE_URL + "/advanced_coal_and_gas_combution.html",
        "Particles and droplets"         : _BASE_URL + "/advanced_particle_tracking.html",
        "Particles and droplets tracking": _BASE_URL + "/advanced_particle_tracking.html",
        "Turbomachinery"                 : _BASE_URL + "/advanced_turbomachinery.html",
        "Deformable mesh"                : _BASE_URL + "/advanced_ale.html",
        "Groundwater flows"              : _BASE_URL + "/cs_ug_cdo_gwf.html",
        "Volume conditions"              : _BASE_URL + "/cs_ug_base_setup.html",
        "Immersed volume conditions"     : _BASE_URL + "/cs_ug_base_setup.html",
        "Boundary conditions"            : _BASE_URL + "/cs_ug_base_setup.html",
        "Immersed boundary conditions"   : _BASE_URL + "/cs_ug_base_setup.html",
        "Coupling parameters"            : _BASE_URL + "/cs_ug_base_setup.html",
        "Time settings"                  : _BASE_URL + "/cs_ug_base_setup.html",
        "Start/Restart"                  : _BASE_URL + "/cs_ug_base_setup.html",
        "Numerical parameters"           : _BASE_URL + "/cs_ug_base_setup.html",
        "Equation parameters"            : _BASE_URL + "/cs_ug_base_setup.html",
        "Postprocessing"                 : _BASE_URL + "/cs_ug_output.html",
        "Calculator"                     : _BASE_URL + "/cs_ug_output.html",
        "Time averages"                  : _BASE_URL + "/cs_ug_output.html",
        "Volume solution control"        : _BASE_URL + "/cs_ug_output.html",
        "Surface solution control"       : _BASE_URL + "/cs_ug_output.html",
        "Profiles"                       : _BASE_URL + "/cs_ug_output.html",
        "Balance by zone"                : _BASE_URL + "/cs_ug_output.html",
        "Performance settings"           : _BASE_URL + "/cs_ug_parallel.html",
    }

    @Slot(QPoint)
    def slotContextMenuDoc(self, pos):
        """
        Show context menu with documentation link on right click in browser tree.
        """
        index = self.Browser.treeView.indexAt(pos)
        if not index.isValid():
            return
        page_name = self.Browser.treeView.model().data(index, Qt.ItemDataRole.DisplayRole)
        if not page_name:
            return

        menu = QMenu(self)
        doc_action = menu.addAction("📖 Open documentation")

        url = self.pageDocUrl(index)

        action = menu.exec(self.Browser.treeView.viewport().mapToGlobal(pos))
        if action == doc_action:
            QDesktopServices.openUrl(QUrl(url))

    def slotUndo(self):
        """
        public slot
        """
        if self.case['undo'] != []:
            python_record = self.case['dump_python'].pop()
            self.case['python_redo'].append([python_record[0],
                                             python_record[1],
                                             python_record[2]])

            last_record = self.case['undo'].pop()
            self.case.record_func_prev = None
            self.case.xml_prev = ""
            self.case['redo'].append([last_record[0],
                                      self.case.toString(),
                                      last_record[2],
                                      last_record[3]])

            self.case.parseString(last_record[1])
            self.Browser.activeSelectedPage(last_record[2])
            self.Browser.configureTree(self.case)
            self.case['current_index'] = last_record[2]
            self.case['current_tab'] = last_record[3]

            self.slotUndoRedoView()

            p = displaySelectedPage(last_record[0],
                                    self,
                                    self.case,
                                    stbar=self.statusbar,
                                    tree=self.Browser)
            self.scrollArea.setWidget(p)


    def slotRedo(self):
        """
        public slot
        """
        if self.case['redo'] != []:
            python_record = self.case['python_redo'].pop()
            self.case['dump_python'].append([python_record[0],
                                             python_record[1],
                                             python_record[2]])

            last_record = self.case['redo'].pop()
            self.case.record_func_prev = None
            self.case.xml_prev = ""
            self.case['undo'].append([last_record[0],
                                      self.case.toString(),
                                      last_record[2],
                                      last_record[3]])

            self.case.parseString(last_record[1])
            self.Browser.activeSelectedPage(last_record[2])
            self.Browser.configureTree(self.case)
            self.case['current_index'] = last_record[2]
            self.case['current_tab'] = last_record[3]

            self.slotUndoRedoView()

            p = displaySelectedPage(last_record[0],
                                    self,
                                    self.case,
                                    stbar=self.statusbar,
                                    tree=self.Browser)
            self.scrollArea.setWidget(p)


    def slotUndoRedoView(self):
        if self.case['undo']:
            self.actionUndo.setEnabled(True)
        else:
            self.actionUndo.setEnabled(False)

        if self.case['redo']:
            self.actionRedo.setEnabled(True)
        else:
            self.actionRedo.setEnabled(False)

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

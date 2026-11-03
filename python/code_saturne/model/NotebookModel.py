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
- NotebookModel
"""

#-------------------------------------------------------------------------------
# Library modules import
#-------------------------------------------------------------------------------

from math import sqrt
import os, sys, unittest

#-------------------------------------------------------------------------------
# Application modules import
#-------------------------------------------------------------------------------

from code_saturne.model.Common import *
from code_saturne.model.XMLvariables import Model, Variables

#-------------------------------------------------------------------------------
# Value types
#-------------------------------------------------------------------------------

# Possible types of notebook variables, also used for typed GUI fields.
# Variables without a type attribute are real (older setup files).

VALUE_TYPES = ('real', 'integer', 'string')

# A numerical value defined by a notebook variable holds the name of the
# variable instead of a number, for example:
#   <time_step_ref>dt</time_step_ref>
# This name is replaced by the variable value when the value is read,
# both by the GUI (see XMLengine) and by the solver.

#-------------------------------------------------------------------------------
# Notebook model class
#-------------------------------------------------------------------------------

class NotebookModel(Model):

    def __init__(self, case):

        """
        Constructor.
        """
        self.case = case

        self.node_pp   = self.case.xmlGetNode('physical_properties')
        if not self.node_pp:
            self.node_pp = self.case.root().xmlInitNode('physical_properties')
        self.node_note = self.node_pp.xmlInitNode('notebook')


    def defaultNotebookValues(self):
        """
        Return in a dictionnary which contains default values
        """
        default = {}
        default['val']         = 0.0
        default['type']        = "real"
        default['name']        = "var"
        default['oturns']      = "No"
        default['editable']    = "No"
        default['restart']     = "Yes"
        default['log']         = "No"
        default['description'] = ""

        return default


    def getVarList(self):
        """
        Return list of id
        """
        lst = []
        for nn in self.node_note.xmlGetNodeList("var"):
            lst.append(int(nn['id']))
        return lst


    def getVarNameList(self):
        """
        Return list of name
        """
        lst = []
        for nn in self.node_note.xmlGetNodeList("var"):
            lst.append(nn['name'])
        return lst


    def getNotebookList(self):
        """
        Return list of (name, value) tuples of numerical variables
        (real or integer), which may be used in formulas.
        """
        lst = []
        for nn in self.node_note.xmlGetNodeList("var"):
            if self.__nodeType(nn) != 'string':
                lst.append((nn['name'], nn['value']))
        return lst


    def getTypedVariables(self):
        """
        Return a dictionary {name: (type, value)} of all variables,
        values being given as strings.
        """
        variables = {}
        for nn in self.node_note.xmlGetNodeList("var"):
            value = nn['value']
            if value is None:
                value = str(self.defaultNotebookValues()['val'])
            variables[nn['name']] = (self.__nodeType(nn), value)
        return variables


    def __nodeType(self, node):
        """
        Return the type of a variable node, without modifying it.
        """
        vtype = node['type']
        if vtype not in VALUE_TYPES:
            vtype = self.defaultNotebookValues()['type']
        return vtype


    @staticmethod
    def convertValue(value, vtype):
        """
        Convert a value (given as a string) to the given type, and
        return it as a string, or None if it cannot be converted
        without loss (for example 2.5 to an integer).
        """
        value = str(value).strip()

        if vtype == 'integer':
            try:
                return str(int(value))
            except ValueError:
                pass
            try:
                x = float(value)
                if x.is_integer():
                    return str(int(x))
            except (ValueError, OverflowError):
                pass
            return None

        elif vtype == 'real':
            try:
                float(value)
                return value
            except ValueError:
                return None

        return value


    def __referencingNodes(self, name):
        """
        Return the list of nodes whose value is defined by the given
        notebook variable, that is whose text is the variable name.
        """
        nodes = []
        if not name:
            return nodes

        root = self.case.root()
        notebook = self.node_note.el
        stack = [root.el]
        while stack:
            el = stack.pop()
            if el is notebook:
                continue
            text = ''
            for c in el.childNodes:
                if c.nodeType == c.ELEMENT_NODE:
                    stack.append(c)
                elif c.nodeType == c.TEXT_NODE:
                    text += c.data
            if text.strip() == name:
                nodes.append(root._inst(el))

        return nodes


    def __replaceReferences(self, name, text):
        """
        Replace the name of a variable by a given text (a new name or
        a value) in the nodes whose value is defined by this variable.
        """
        for node in self.__referencingNodes(name):
            node.xmlSetTextNode(str(text), keep_names=False)


    def __removeReference(self, element):
        """
        If the value of an element is defined by a notebook variable,
        replace the variable name by its value.
        """
        name = element.xmlGetTextNode()
        if name:
            name = name.strip()
            if name in self.getVarNameList():
                value = self.node_note.xmlGetNode("var", name=name)['value']
                element.xmlSetTextNode(value, keep_names=False)


    @Variables.noUndo
    def getDataReference(self, node, tag):
        """
        Return the name of the notebook variable defining the value of
        the child 'tag' of 'node', or None.
        """
        child = node.xmlGetChildNode(tag)
        if child:
            text = child.xmlGetTextNode()
            if text:
                text = text.strip()
                if text in self.getVarNameList():
                    return text
        return None


    @Variables.undoLocal
    def setDataReference(self, node, tag, name):
        """
        Define the value of the child 'tag' of 'node' by a notebook
        variable, writing the variable name instead of the value, or
        replace the name by the value if name is None.
        The value itself must be set beforehand.
        """
        if not name:
            child = node.xmlGetChildNode(tag)
            if child:
                self.__removeReference(child)
            return
        if name not in self.getVarNameList():
            raise ValueError("Unknown notebook variable: %s" % name)
        node.xmlInitChildNode(tag).xmlSetTextNode(name)


    @Variables.undoGlobal
    def addVariable(self):
        """
        Return list of case
        """
        idx = len(self.node_note.xmlGetNodeList("var"))
        name = self.defaultNotebookValues()['name'] + str(idx)
        node = self.node_note.xmlInitChildNode("var", id = idx, name = name)


    @Variables.undoGlobal
    def deleteVariable(self, idx):
        """
        Return list of case
        """
        n = self.node_note.xmlGetNode("var", id = idx)
        if n:
            # Values defined by this variable keep their current value
            value = n['value']
            if value is None:
                value = self.defaultNotebookValues()['val']
            self.__replaceReferences(n['name'], value)

            n.xmlRemoveNode()

            for node in self.node_note.xmlGetNodeList('var'):
                try:
                    if int(node['id']) > idx:
                        node['id'] = str(int(node['id']) - 1)
                except:
                    pass


    @Variables.undoGlobal
    def ImportVariableFromFile(self, name):
        """
        read a file and add/update variables
        """
        base, ext = os.path.splitext(name)
        ficIn = open(name, 'r')
        for line in ficIn.readlines():
            if ext == '.txt':
                content = line.split()
            else:
                content = line.split(',')

            if len(content) >= 2:
                var     = content[0]
                value   = content[1]
                oturns  = None
                restart = None
                log     = None
                descr   = None

                if len(content) >= 3:
                    oturns = content[2]
                else:
                    oturns = "No"

                if len(content) >= 4:
                    restart = content[3]
                else:
                    restart = "Yes"

                if len(content) >= 5:
                    log = content[4]
                else:
                    log = "No"

                if len(content) >= 6:
                    descr = content[5]
                else:
                    descr = ""

                if var in self.getVarNameList():
                    node = self.node_note.xmlGetNode("var", name = var)
                    node['value']       = value
                    node['oturns']      = oturns
                    node['restart']     = restart
                    node['log']         = log
                    node['description'] = descr
                else:
                    self.addVariable()
                    idx = len(self.getVarList())
                    self.setVariableValue(value, idx=idx-1)
                    self.setVariableName(idx-1, var)
                    self.setVariableOt(idx-1, oturns)
                    self.setVariableRestart(restart, idx=idx-1)
                    self.setVariableLog(idx-1, log)


    @Variables.noUndo
    def getVariableName(self, idx):
        """
        Return name of variable
        """
        name = self.defaultNotebookValues()['name'] + str(idx)
        node = self.node_note.xmlInitChildNode("var", id = idx)
        if node:
            name = node['name']
        else:
            self.setVariableName(idx, name)

        return name


    @Variables.undoGlobal
    def setVariableName(self, idx, name):
        """
        Set the name of a variable, and update the values referencing it.
        """
        node = self.node_note.xmlInitChildNode("var", id = idx)
        old_name = node['name']
        node['name'] = name

        if old_name and old_name != name:
            self.__replaceReferences(old_name, name)


    @Variables.noUndo
    def getVariableValue(self, idx):
        """
        Return name of variable
        """
        node = self.node_note.xmlInitChildNode("var", id = idx)
        value = node['value']
        if not value:
            value = self.defaultNotebookValues()['val']
            self.setVariableValue(value, idx=idx)

        return value


    @Variables.undoGlobal
    def setVariableValue(self, val, idx=None, var = None):
        """
        Return list of case
        """
        if idx != None:
            node = self.node_note.xmlInitChildNode("var", id = idx)
        elif var != None:
            node = self.node_note.xmlInitChildNode("var", name = var)
        else:
            raise Exception("No id or name were specified for setVariableValue")

        node['value'] = val


    @Variables.noUndo
    def getVariableType(self, idx):
        """
        Return the type of a variable ('real', 'integer' or 'string').
        """
        vtype = self._getVariableAttr(idx, 'type')
        if vtype not in VALUE_TYPES:
            vtype = self.defaultNotebookValues()['type']
        return vtype


    @Variables.undoGlobal
    def setVariableType(self, idx, vtype):
        """
        Set the type of a variable, converting its value if needed.
        Return False if the current value cannot be converted without
        loss (the variable is then left unchanged), True otherwise.
        """
        if vtype not in VALUE_TYPES:
            raise ValueError("Unknown notebook variable type: %s" % vtype)

        node = self.node_note.xmlInitChildNode("var", id = idx)
        old_type = self.__nodeType(node)
        if old_type == vtype:
            return True

        value = node['value']
        if value is None:
            value = str(self.defaultNotebookValues()['val'])
        new_value = self.convertValue(value, vtype)
        if new_value is None:
            return False

        # A string value cannot define a numerical value, so values
        # defined by this variable keep their current value.
        if vtype == 'string':
            self.__replaceReferences(node['name'], value)

        self._setVariableAttr(idx, 'type', vtype)
        self.setVariableValue(new_value, idx=idx)

        return True


    @Variables.undoGlobal
    def _setVariableAttr(self, idx, a, val):
        """
        Set value of attribute, set default value if not available.
        """
        node = self.node_note.xmlInitChildNode("var", id=idx)
        node[a] = val

        # If default value set the hidden value for cleanup
        if val == self.defaultNotebookValues()[a]:
            node["_{}".format(a)] = val
        else:
            node.xmlDelAttribute("_{}".format(a))


    @Variables.noUndo
    def _getVariableAttr(self, idx, a):
        """
        Get value of attribute, set default value if not available.
        """
        node = self.node_note.xmlInitChildNode("var", id=idx)

        retval = node[a]
        if not retval:
            retval = self.defaultNotebookValues()[a]
            self._setVariableAttr(idx, a, retval)

        return retval


    @Variables.noUndo
    def getVariableOt(self, idx):
        """
        Return 'Yes' or 'No' as an answer to the question, is the variable
        used for an OpenTurns study.
        """
        node = self.node_note.xmlInitChildNode("var", id = idx)
        otval = node['oturns']
        if not otval:
            otval = self.defaultNotebookValues()['oturns']
            self.setVariableOt(idx, otval)

        return otval


    @Variables.undoGlobal
    def setVariableOt(self, idx, otval):
        """
        Sets the flag for OpenTurns variable or not
        """
        node = self.node_note.xmlInitChildNode("var", id = idx)
        node['oturns'] = otval


    @Variables.noUndo
    def getVariableEditable(self, idx):
        """
        Return Yes or No to indicate if the parameter value can be modified.
        """
        editable = self._getVariableAttr(idx, 'editable')

        return editable


    @Variables.undoGlobal
    def setVariableEditable(self, idx, editable):
        """
        Set Yes or No to indicate if the parameter value can be modified.
        """
        self._setVariableAttr(idx, 'editable', editable)

        # editable parameter are printed in log file by default
        if editable == "Yes":
            self._setVariableAttr(idx, 'log', editable)


    @Variables.noUndo
    def getVariableRestart(self, idx):
        """
        Return Yes or No to indicate if the parameter value will be read
        when reading a restart file.
        """
        restart = self._getVariableAttr(idx, 'restart')

        return restart


    @Variables.undoGlobal
    def setVariableRestart(self, restart, idx = None, var = None):
        """
        Set Yes or No to indicate if the parameter value will be read
        when reading a restart file.
        """
        if idx != None:
            self._setVariableAttr(idx, 'restart', restart)
        elif var != None:
            node = self.node_note.xmlInitChildNode("var", name = var)
            node['restart'] = restart

            # If default value set the hidden value for cleanup
            if restart == self.defaultNotebookValues()['restart']:
                node["_{}".format('restart')] = restart
            else:
                node.xmlDelAttribute("_{}".format('restart'))

        else:
            raise Exception("No id or name were specified for setVariableRestart")

    @Variables.noUndo
    def getVariableLog(self, idx):
        """
        Return Yes or No to indicate if the parameter value will be printed
        in the default log file.
        """
        log = self._getVariableAttr(idx, 'log')

        return log


    @Variables.undoGlobal
    def setVariableLog(self, idx, log):
        """
        Set Yes or No to indicate if the parameter value will be printed
        in the default log file.
        """
        self._setVariableAttr(idx, 'log', log)


    @Variables.noUndo
    def getVariableDescription(self, idx):
        """
        Return variable's description
        """
        descr = self.defaultNotebookValues()['description'] + str(idx)
        node = self.node_note.xmlInitChildNode("var", id = idx)
        if node:
            descr = node['description']
        else:
            self.setVariableDescription(idx, name)

        return descr


    @Variables.undoGlobal
    def setVariableDescription(self, idx, description):
        """
        Set the variable description
        """
        node = self.node_note.xmlInitChildNode("var", id = idx)
        node['description'] = description


#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

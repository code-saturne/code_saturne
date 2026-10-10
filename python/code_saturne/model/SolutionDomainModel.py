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
This module defines the XML calls for preprocessor execution
This module contains the following classes and function:
- MeshModel
- SolutionDomainModel
"""

#-------------------------------------------------------------------------------
# Library modules import
#-------------------------------------------------------------------------------

import sys, unittest
import os, sys, types

#-------------------------------------------------------------------------------
# Application modules import
#-------------------------------------------------------------------------------

from code_saturne.model.XMLvariables import Variables, Model
from code_saturne.model.XMLmodel import ModelTest

#-------------------------------------------------------------------------------
# Utility function
#-------------------------------------------------------------------------------

def RelOrAbsPath(path, case_dir):
    """
    Return a relative filepath in a same study, an absolute path otherwise.
    """

    study_dir = os.path.split(case_dir)[0]

    if path.find(study_dir) == 0:

        if hasattr(os.path, 'relpath'):
            return os.path.relpath(path, case_dir)

        elif path.find(case_dir) == 0:
            return path[len(case_dir)+1:]

        else:
            return os.path.join('..', path[len(study_dir)+1:])

    else:
        return path

#-------------------------------------------------------------------------------
# Utility function: get run type from case
#-------------------------------------------------------------------------------

def getRunType(case):
    """
    This function allows querying a case for its run type
    """

    val = None

    node_mgt = case.xmlGetNode('calculation_management')
    if node_mgt:
        val = node_mgt.xmlGetString('run_type')

    if not val:
        val = 'standard'

    case['run_type'] = val

    return val


#-------------------------------------------------------------------------------
# Utility function: get run type from case
#-------------------------------------------------------------------------------

def getMeshOriginType(case):

    val = None

    node_sold = case.xmlGetNode('solution_domain')
    if node_sold:
        node = node_sold.xmlGetChildNode('mesh_origin')
        if node:
            val = node['choice']

    return val


#-------------------------------------------------------------------------------
# Class Mesh Model
#-------------------------------------------------------------------------------

class MeshModel:
    """
    This class manages meshes's extension file and formats
    """
    def __init__(self):
        """
        Constructor.

        Initialize the dictionary file extension => format.
        """
        self.ext = {'case':'ensight',
                    'cgns':'cgns',
                    'csm':'code_saturne',
                    'des':'des',
                    'med':'med',
                    'msh':'gmsh',
                    'neu':'gambit',
                    'ccm':'ccm',
                    'unv':'ideas'}


    def getMeshExtension(self, mesh):
        """
        Public method.

        @return: Extension of the mesh file if it exists.
        @rtype: C{String}
        """
        # first check if the mesh is compressed with gzip
        if mesh.endswith(".gz"):
            mesh = mesh[:-3]

        extension = ""
        last_caracters = (mesh.split(".")[-1:])[0]
        if last_caracters in list(self.ext.keys()):
            extension = last_caracters
        return extension


    def getMeshFormat(self, mesh):
        """
        Public method.

        @return: Format of the mesh, if the extension is given.
        @rtype: C{String}
        """
        format = ""
        extension = self.getMeshExtension(mesh)
        if extension:
            format = self.ext[extension]
        return format


    def getExtensionFileList(self):
        """
        Public method.

        @return: List of all authorized extensions for mesh files.
        @rtype: C{List}
        """
        return list(self.ext.keys())


    def getBuildFormatList(self):
        """
        Public method.

        @return: List of number, format and description for view of popup.
        @rtype: C{List} of C{2-tuple}
        """
        lst = [('ensight',      'EnSight',           ' (*.case)' ),
               ('cgns',         'CGNS',              ' (*.cgns)' ),
               ('code_saturne', 'code_saturne mesh', ' (*.csm)'  ),
               ('des',          'Simail/NOPO',       ' (*.des)'  ),
               ('med',          'MED',               ' (*.med)'  ),
               ('gmsh',         'Gmsh',              ' (*.msh)'  ),
               ('gambit',       'GAMBIT Neutral',    ' (*.neu)'  ),
               ('ccm',          'STAR-CCM+',         ' (*.ccm)'  ),
               ('ideas',        'I-deas universal',  ' (*.unv)'  )]

        return lst


    def getFileFormatList(self):
        """
        Public method.

        @return: List of format and associated text for research file.
        @rtype: C{List} of C{2-tuple}
        """
        lst = [("All files",                 "*"      ),
               ("EnSight (6 or Gold) files", "*.case" ),
               ("CGNS files",                "*.cgns" ),
               ("code_saturne mesh files",    "*.csm"  ),
               ("Simail (NOPO) files",       "*.des"  ),
               ("MED files",                 "*.med"  ),
               ("GMSH files",                "*.msh"  ),
               ("GAMBIT Neutral files",      "*.neu"  ),
               ("STAR-CCM+",                 "*.ccm"  ),
               ("I-deas universal files",    "*.unv"  )]

        return lst


#-------------------------------------------------------------------------------
# Class PreproOpNode
#-------------------------------------------------------------------------------

class PreproOpNode(dict):
    """
    Preprocessing pipeline operation node.
    """
    def __init__(self, *args, **kwargs):
        """
        Constructor.
        """
        super().__init__()
        self['name'] = ''
        self['op_type'] = 'user_defined'
        self['verbosity'] = 1
        self['visualization'] = 1
        self['source'] = ''
        self['notes'] = ''

        if args:
            if len(args) == 1 and isinstance(args[0], (dict, PreproOpNode)):
                self.update(args[0])
            elif (len(args) == 1 and hasattr(args[0], '__iter__')
                  and not isinstance(args[0], (str, bytes))):
                self.update(dict(args[0]))
            else:
                arg_names = ['name', 'op_type', 'verbosity',
                             'visualization', 'source', 'notes']
                for i, val in enumerate(args):
                    if i < len(arg_names):
                        self[arg_names[i]] = val
        if kwargs:
            self.update(kwargs)
        if 'subsets' in self and isinstance(self['subsets'], list):
            self['subsets'] = [dict(s) for s in self['subsets']]

    @property
    def name(self):
        return self.get('name')

    @name.setter
    def name(self, value):
        self['name'] = value

    @property
    def op_type(self):
        return self.get('op_type')

    @op_type.setter
    def op_type(self, value):
        self['op_type'] = value

    @property
    def verbosity(self):
        return self.get('verbosity')

    @verbosity.setter
    def verbosity(self, value):
        self['verbosity'] = value

    @property
    def visualization(self):
        return self.get('visualization')

    @visualization.setter
    def visualization(self, value):
        self['visualization'] = value

    @property
    def source(self):
        return self.get('source')

    @source.setter
    def source(self, value):
        self['source'] = value

    @property
    def subsets(self):
        return self.get('subsets')

    @subsets.setter
    def subsets(self, value):
        self['subsets'] = value

    def __getattr__(self, name):
        if name in self:
            return self[name]
        raise AttributeError(
            f"'PreproOpNode' object has no attribute '{name}'")

    def __setattr__(self, name, value):
        self[name] = value

    def copy(self):
        cp = PreproOpNode(super().copy())
        if 'subsets' in cp and isinstance(cp['subsets'], list):
            cp['subsets'] = [dict(s) for s in cp['subsets']]
        return cp


# Aliases for compatibility
PreproNode = PreproOpNode
PreproOperationNode = PreproOpNode


# Default operation parameters
DEFAULT_OP_PARAMS = {
    'subdivide_warped': {'angle': 0.01},
    'smoothe': {'smooth_angle': 25.0},
    'face_joining': {'selector': 'all[]', 'fraction': 0.1, 'plane': 25.0},
    'periodicity': {'selector': 'all[]', 'fraction': 0.1, 'plane': 25.0,
                    'mode': 'translation',
                    'translation_x': 0.0, 'translation_y': 0.0, 'translation_z': 0.0},
    'extrude': {'subsets': [{'name': '1', 'selector': 'all[]',
                             'layers_number': 2, 'thickness': 1.0,
                             'reason': 1.5}]},
    'boundary_layer': {'subsets': [{'name': '1', 'selector': 'all[]',
                                    'layers_number': 2, 'thickness': 1.0,
                                    'reason': 1.5}]},
    'boundary_insert': {'selector': 'all[]'},
}


#-------------------------------------------------------------------------------
# Class PreproOperationsPipeline
#-------------------------------------------------------------------------------

class PreproOperationsPipeline:
    """
    Class providing operations on preprocessing XML nodes (joining, periodicity, thin walls).
    Can operate directly on preprocessor pipeline operation nodes (<operation>)
    or legacy nodes (<face_joining>, <face_periodicity>, <thin_wall>).
    """

    def _resolvePerioNode(self, node):
        if hasattr(node, 'xmlGetString') or hasattr(node, 'xmlGetChildNode'):
            return node
        if hasattr(self, '_getPerioNode'):
            return self._getPerioNode(node)
        return None

    def _resolveJoinNode(self, node):
        if hasattr(node, 'xmlGetString') or hasattr(node, 'xmlGetChildNode'):
            return node
        if hasattr(self, '_getJoinNode'):
            return self._getJoinNode(node)
        return None

    def _resolveThinWallNode(self, node):
        if hasattr(node, 'xmlGetString') or hasattr(node, 'xmlGetChildNode'):
            return node
        if hasattr(self, '_getThinWallNode'):
            return self._getThinWallNode(node)
        return None

    def _addJoinSelect(self, node, select):
        """
        Add faces to node (join, periodic, or operation) with dictionary select.
        """
        target = self._resolveJoinNode(node)
        if not target:
            return
        for sel, txt in [ (select.get('selector'),      'selector'),
                          (select.get('fraction'),      'fraction'),
                          (select.get('plane'),         'plane'),
                          (select.get('verbosity'),     'verbosity'),
                          (select.get('visualization'), 'visualization')]:
            if sel is not None and sel != '':
                target.xmlSetData(txt, sel)
            else:
                target.xmlRemoveChild(txt)

    def _getFaces(self, node):
        """
        Return values found for faces selection for a given node.
        """
        target = self._resolveJoinNode(node)
        default = {}
        default['selector'] = ""
        default['fraction'] = ""
        default['plane'] = ""
        default['verbosity'] = ""
        default['visualization'] = ""

        if target:
            default['selector']      = target.xmlGetString('selector')
            default['fraction']      = target.xmlGetString('fraction')
            default['plane']         = target.xmlGetString('plane')
            default['verbosity']     = target.xmlGetString('verbosity')
            default['visualization'] = target.xmlGetString('visualization')
            if not default['selector']:
                default['selector'] = "all[]"
            if not default['fraction']:
                default['fraction'] = "0.1"
            if not default['plane']:
                default['plane'] = "25"
            if not default['verbosity']:
                default['verbosity'] = "1"
            if not default['visualization']:
                default['visualization'] = "1"
        else:
            default = {}

        return default

    def _removeJoinChildren(self, node):
        """
        Remove all child nodes of node for one faces selection.
        """
        target = self._resolveJoinNode(node)
        if target:
            for tag in ('selector',
                        'fraction',
                        'plane',
                        'verbosity',
                        'visualization'):
                target.xmlRemoveChild(tag)

    def _addThinWallSelect(self, node, select):
        """
        Add faces to thin wall node (or operation).
        """
        target = self._resolveThinWallNode(node)
        if target:
            if isinstance(select, dict):
                sel = select.get('selector', 'all[]')
            else:
                sel = select
            target.xmlSetData('selector', sel)

    def _removeThinWallChildren(self, node):
        """
        Remove all child nodes of node for thin wall.
        """
        target = self._resolveThinWallNode(node)
        if target:
            target.xmlRemoveChild('selector')

    def _getThinWall(self, node):
        """
        Return faces selection named 'number' for thin wall.
        """
        target = self._resolveThinWallNode(node)
        if target:
            return target.xmlGetString('selector') or "all[]"
        return "all[]"

    def _setPeriodicNewMode(self, node, new_mode):
        """
        Set mode of given periodicity node (or operation).
        """
        perio_node = self._resolvePerioNode(node)
        if perio_node:
            perio_node['mode'] = new_mode

    def _setTranslationDefault(self, node):
        """
        Put default values of translation for periodic translation.
        """
        perio_node = self._resolvePerioNode(node)
        if perio_node:
            nList = perio_node.xmlInitChildNodeList('translation')
            val = self.defaultValues()['transfo_val'] if hasattr(self, 'defaultValues') else 0.0
            for n in nList:
                n.xmlSetData('translation_x', val)
                n.xmlSetData('translation_y', val)
                n.xmlSetData('translation_z', val)

    def _setRotationDefault(self, node):
        """
        Put default values of rotation for periodic rotation.
        """
        perio_node = self._resolvePerioNode(node)
        if perio_node:
            nList = perio_node.xmlInitChildNodeList('rotation')
            val = self.defaultValues()['transfo_val'] if hasattr(self, 'defaultValues') else 0.0
            for n in nList:
                n.xmlSetData('angle', val)
                n.xmlSetData('axis_x', val)
                n.xmlSetData('axis_y', val)
                n.xmlSetData('axis_z', val)
                n.xmlSetData('invariant_x', val)
                n.xmlSetData('invariant_y', val)
                n.xmlSetData('invariant_z', val)

    def _setMixedDefault(self, node):
        """
        Put default values of mixed matrix for periodic transformation.
        """
        perio_node = self._resolvePerioNode(node)
        if perio_node:
            nList = perio_node.xmlInitChildNodeList('mixed')
            for n in nList:
                for txt in ('matrix_12', 'matrix_13', 'matrix_14',
                            'matrix_21', 'matrix_23', 'matrix_24',
                            'matrix_31', 'matrix_32', 'matrix_34'):
                    n.xmlSetData(txt, 0.0)
                for txt in ('matrix_11', 'matrix_22', 'matrix_33'):
                    n.xmlSetData(txt, 1.0)

    def getPeriodicityMode(self, node):
        """
        Get mode of transformation of periodic boundary.
        """
        perio_node = self._resolvePerioNode(node)
        if perio_node:
            mode = perio_node['mode']
            if not mode:
                mode = self.defaultValues()['perio_mode'] if hasattr(self, 'defaultValues') else 'translation'
            return mode
        return 'translation'

    def updatePeriodicityMode(self, node, mode):
        """
        Update transformation mode for a periodic boundary.
        """
        perio_node = self._resolvePerioNode(node)
        if not perio_node:
            return

        if hasattr(self, 'isInList'):
            self.isInList(mode, ('translation', 'rotation', 'mixed'))

        if perio_node['mode'] != mode:
            perio_node['mode'] = mode

            if mode in ('translation', 'rotation', 'mixed'):
                if not perio_node.xmlGetChildNode(mode):
                    if mode == "translation":
                        self._setTranslationDefault(perio_node)
                    elif mode == "rotation":
                        self._setRotationDefault(perio_node)
                    elif mode == "mixed":
                        self._setMixedDefault(perio_node)

    def deletePeriodicity(self, node):
        """
        Delete a transformation in periodic boundary.
        """
        perio_node = self._resolvePerioNode(node)
        if perio_node:
            perio_node.xmlRemoveNode()
            if isinstance(node, int) and hasattr(self, 'getPeriodicSelectionsCount'):
                if node < self.getPeriodicSelectionsCount():
                    self._updatePerioSelectionNumbers()

    def getTranslationDirection(self, node):
        """
        Get values of translation for periodic translation.
        """
        perio_node = self._resolvePerioNode(node)
        if not perio_node:
            return "0", "0", "0"
        n = perio_node.xmlGetChildNode('translation')
        if not n:
            dx = perio_node.xmlGetString('translation_x')
            dy = perio_node.xmlGetString('translation_y')
            dz = perio_node.xmlGetString('translation_z')
            return dx or "0", dy or "0", dz or "0"
        dx = n.xmlGetString('translation_x')
        dy = n.xmlGetString('translation_y')
        dz = n.xmlGetString('translation_z')
        return dx, dy, dz

    def setTranslationDirection(self, node, dir, valcoor):
        """
        Put values of translation for periodic translation.
        """
        if hasattr(self, 'isFloat'):
            self.isFloat(valcoor)
            self.isInList(dir, ('translation_x', 'translation_y', 'translation_z'))

        perio_node = self._resolvePerioNode(node)
        if not perio_node:
            return

        nList = perio_node.xmlGetChildNodeList('translation')
        if not nList:
            nList = perio_node.xmlInitChildNodeList('translation')
        for n in nList:
            n.xmlSetData(dir, valcoor)

    def getRotationDirection(self, node):
        """
        Get values for director vector rotation for periodic translation.
        """
        perio_node = self._resolvePerioNode(node)
        if not perio_node:
            return "0", "0", "1"
        n = perio_node.xmlGetChildNode('rotation')
        if not n:
            rx = perio_node.xmlGetString('axis_x')
            ry = perio_node.xmlGetString('axis_y')
            rz = perio_node.xmlGetString('axis_z')
            return rx or "0", ry or "0", rz or "1"
        rx = n.xmlGetString('axis_x')
        ry = n.xmlGetString('axis_y')
        rz = n.xmlGetString('axis_z')
        return rx, ry, rz

    def setRotationVector(self, node, dir, valcoor):
        """
        Put values for director vector rotation for periodic translation.
        """
        if hasattr(self, 'isFloat'):
            self.isFloat(valcoor)
            self.isInList(dir, ("axis_x", "axis_y", "axis_z"))

        perio_node = self._resolvePerioNode(node)
        if not perio_node:
            return

        n = perio_node.xmlGetChildNode('rotation')
        if not n:
            n = perio_node.xmlInitChildNode('rotation')
        n.xmlSetData(dir, valcoor)

    def getRotationAngle(self, node):
        """
        Get angle for rotation for periodic rotation.
        """
        perio_node = self._resolvePerioNode(node)
        if not perio_node:
            return "0"
        n = perio_node.xmlGetChildNode('rotation')
        if not n:
            return perio_node.xmlGetString('angle') or "0"
        return n.xmlGetString('angle')

    def setRotationAngle(self, node, angle):
        """
        Put angle for rotation for periodic rotation.
        """
        if hasattr(self, 'isGreaterOrEqual'):
            self.isGreaterOrEqual(angle, 0.0)

        perio_node = self._resolvePerioNode(node)
        if not perio_node:
            return

        n = perio_node.xmlGetChildNode('rotation')
        if not n:
            n = perio_node.xmlInitChildNode('rotation')
        n.xmlSetData('angle', angle)

    def getRotationCenter(self, node):
        """
        Get coordinates of center of rotation for periodic transformation.
        """
        perio_node = self._resolvePerioNode(node)
        if not perio_node:
            return "0", "0", "0"
        mode = self.getPeriodicityMode(perio_node)
        if hasattr(self, 'isInList'):
            self.isInList(mode, ('rotation',))

        n = perio_node.xmlGetChildNode('rotation')
        if not n:
            px = perio_node.xmlGetString('invariant_x')
            py = perio_node.xmlGetString('invariant_y')
            pz = perio_node.xmlGetString('invariant_z')
            return px or "0", py or "0", pz or "0"
        px = n.xmlGetString('invariant_x')
        py = n.xmlGetString('invariant_y')
        pz = n.xmlGetString('invariant_z')
        return px, py, pz

    def setRotationCenter(self, node, pos, val):
        """
        Put coordinates of center of rotation for periodic transformation.
        """
        if hasattr(self, 'isFloat'):
            self.isFloat(val)
            self.isInList(pos, ('invariant_x', 'invariant_y', 'invariant_z'))

        perio_node = self._resolvePerioNode(node)
        if not perio_node:
            return
        mode = self.getPeriodicityMode(perio_node)
        if hasattr(self, 'isInList'):
            self.isInList(mode, ('rotation',))

        n = perio_node.xmlGetChildNode('rotation')
        if not n:
            n = perio_node.xmlInitChildNode('rotation')
        n.xmlSetData(pos, val)

    def getTransformationMatrix(self, node):
        """
        Get values of matrix of rotation for periodic transformation.
        """
        perio_node = self._resolvePerioNode(node)
        if not perio_node:
            return tuple(["0.0"] * 12)
        mode = self.getPeriodicityMode(perio_node)
        if hasattr(self, 'isInList'):
            self.isInList(mode, ('mixed',))

        n = perio_node.xmlGetChildNode('mixed')
        src = n if n else perio_node
        m = []
        for r in range(1, 4):
            for c in range(1, 5):
                tag = f"matrix_{r}{c}"
                val = src.xmlGetString(tag)
                if not val:
                    val = "1.0" if (r == c and r <= 3) else "0.0"
                m.append(val)
        return tuple(m)

    def setTransformationMatrix(self, node, pos, val):
        """
        Put values of matrix of rotation for periodic transformation.
        """
        if hasattr(self, 'isFloat'):
            self.isFloat(val)
            self.isInList(pos, ('matrix_11','matrix_12', 'matrix_13','matrix_14',
                                'matrix_21','matrix_22', 'matrix_23','matrix_24',
                                'matrix_31','matrix_32', 'matrix_33','matrix_34'))

        perio_node = self._resolvePerioNode(node)
        if not perio_node:
            return
        mode = self.getPeriodicityMode(perio_node)
        if hasattr(self, 'isInList'):
            self.isInList(mode, ('mixed',))

        n = perio_node.xmlGetChildNode('mixed')
        if not n:
            n = perio_node.xmlInitChildNode('mixed')
        n.xmlSetData(pos, val)

    def getPeriodicFaces(self, node):
        """
        Return faces selection for given periodic transformation.
        """
        perio_node = self._resolvePerioNode(node)
        if perio_node:
            return self._getFaces(perio_node)
        return {}

    def replacePeriodicFaces(self, node, select):
        """
        Replace values of faces selection for periodic transformation, by select.
        """
        perio_node = self._resolvePerioNode(node)
        if perio_node:
            self._removeJoinChildren(perio_node)
            self._addJoinSelect(perio_node, select)


#-------------------------------------------------------------------------------
# Class PreproPipelineModel
#-------------------------------------------------------------------------------

class PreproPipelineModel(PreproOperationsPipeline):
    """
    This class manages a mesh preprocessing pipeline
    """
    def __init__(self, case=None):
        """
        Constructor.
        """

        self.type_dict = {'face_joining':     'Joining',
                          'periodicity':      'Periodicity',
                          'extrude':          'Mesh extrusion',
                          'boundary_insert':  'Insert boundary',
                          'boundary_layer':   'Insert boundary layer cells',
                          'smoothe':          'Mesh smoothing',
                          'subdivide_warped': 'Subdivide warped boundary faces',
                          'remove_cells':     'Remove cells',
                          'refine':           'Refine regions',
                          'user_defined':     'User-defined'}

        self.operations = []
        self.case = case

        self.default = PreproOpNode({'name': 'user_defined_1',
                                     'op_type': 'user_defined',
                                     'verbosity': 1,
                                     'visualization': 1,
                                     'source': '',
                                     'notes': ''})

        if self.case is not None:
            self._loadFromXml()

        self._updateDefault()

    def _getNodePrepro(self, create=False):
        """
        Return the preprocessing XML node under solution_domain.
        """
        if self.case is None:
            return None
        node_ecs = self.case.xmlGetNode('solution_domain')
        if node_ecs is None:
            if create:
                node_ecs = self.case.xmlInitNode('solution_domain')
            else:
                return None
        if create:
            return node_ecs.xmlInitNode('preprocessing')
        else:
            return node_ecs.xmlGetNode('preprocessing')

    def _getOpNode(self, idx):
        """
        Return the XML node for operation at index idx.
        """
        node_prepro = self._getNodePrepro(create=False)
        if node_prepro is None:
            return None
        op_nodes = node_prepro.xmlGetNodeList('operation')
        if 0 <= idx < len(op_nodes):
            return op_nodes[idx]
        return None

    def _loadFromXml(self):
        """
        Load operations from XML node solution_domain/preprocessing.
        """
        node_prepro = self._getNodePrepro(create=False)
        if node_prepro is None:
            return

        op_nodes = node_prepro.xmlGetNodeList('operation')
        if not op_nodes:
            node_prepro.xmlRemoveNode()
            return

        self.operations = []
        for op_node in op_nodes:
            op_type = op_node.xmlGetAttribute('op_type', 'user_defined')
            name = op_node.xmlGetAttribute('name', '')
            source = op_node.xmlGetAttribute('source', '')
            if source is None:
                source = ''

            op = PreproOpNode()
            if op_type in DEFAULT_OP_PARAMS:
                op.update(DEFAULT_OP_PARAMS[op_type])

            op['op_type'] = op_type
            op['name'] = name
            op['source'] = source

            for tag in ('verbosity', 'visualization'):
                val = op_node.xmlGetInt(tag)
                if val is not None:
                    op[tag] = val

            notes = op_node.xmlGetString('notes')
            if notes:
                op['notes'] = notes

            if op_type == 'subdivide_warped':
                val = op_node.xmlGetDouble('angle')
                if val is not None:
                    op['angle'] = val

            elif op_type == 'smoothe':
                val = op_node.xmlGetDouble('smooth_angle')
                if val is not None:
                    op['smooth_angle'] = val

            elif op_type == 'face_joining':
                faces = self._getFaces(op_node)
                op.update(faces)
                for k in ('fraction', 'plane'):
                    try:
                        op[k] = float(faces[k])
                    except (ValueError, TypeError):
                        pass
                for k in ('verbosity', 'visualization'):
                    try:
                        op[k] = int(faces[k])
                    except (ValueError, TypeError):
                        pass

            elif op_type == 'periodicity':
                faces = self._getFaces(op_node)
                op.update(faces)
                for k in ('fraction', 'plane'):
                    try:
                        op[k] = float(faces[k])
                    except (ValueError, TypeError):
                        pass
                for k in ('verbosity', 'visualization'):
                    try:
                        op[k] = int(faces[k])
                    except (ValueError, TypeError):
                        pass

                mode = self.getPeriodicityMode(op_node)
                op['mode'] = mode
                if mode == 'translation':
                    dx, dy, dz = self.getTranslationDirection(op_node)
                    try:
                        op['translation_x'] = float(dx)
                        op['translation_y'] = float(dy)
                        op['translation_z'] = float(dz)
                    except (ValueError, TypeError):
                        pass
                elif mode == 'rotation':
                    ang = self.getRotationAngle(op_node)
                    rx, ry, rz = self.getRotationDirection(op_node)
                    px, py, pz = self.getRotationCenter(op_node)
                    try:
                        op['rotation_angle'] = float(ang)
                        op['rotation_dx'] = float(rx)
                        op['rotation_dy'] = float(ry)
                        op['rotation_dz'] = float(rz)
                        op['rotation_x1'] = float(px)
                        op['rotation_y1'] = float(py)
                        op['rotation_z1'] = float(pz)
                    except (ValueError, TypeError):
                        pass
                elif mode == 'mixed':
                    matrix_vals = self.getTransformationMatrix(op_node)
                    idx = 0
                    for r in range(1, 4):
                        for c in range(1, 5):
                            try:
                                op[f"matrix_m{r}{c}"] = float(matrix_vals[idx])
                            except (ValueError, TypeError):
                                op[f"matrix_m{r}{c}"] = matrix_vals[idx]
                            idx += 1

            elif op_type in ('extrude', 'boundary_layer'):
                subsets = []
                subset_nodes = op_node.xmlGetNodeList('subset')
                if not subset_nodes:
                    subset_nodes = op_node.xmlGetNodeList('extrude_mesh')
                for i, sn in enumerate(subset_nodes):
                    s_name = sn['name'] if sn['name'] else str(i + 1)
                    s = {
                        'name': s_name,
                        'selector': sn.xmlGetString('selector') or 'all[]',
                        'layers_number': (sn.xmlGetInt('layers_number')
                                          if sn.xmlGetInt('layers_number') is not None
                                          else 2),
                        'thickness': (sn.xmlGetDouble('thickness')
                                      if sn.xmlGetDouble('thickness') is not None
                                      else 1.0),
                        'reason': (sn.xmlGetDouble('reason')
                                   if sn.xmlGetDouble('reason') is not None
                                   else 1.5),
                    }
                    subsets.append(s)
                if not subsets:
                    val_sel = op_node.xmlGetString('selector')
                    if val_sel is not None:
                        val_l = op_node.xmlGetInt('layers_number')
                        val_t = op_node.xmlGetDouble('thickness')
                        val_r = op_node.xmlGetDouble('reason')
                        subsets.append({
                            'name': '1',
                            'selector': val_sel if val_sel else 'all[]',
                            'layers_number': val_l if val_l is not None else 2,
                            'thickness': val_t if val_t is not None else 1.0,
                            'reason': val_r if val_r is not None else 1.5,
                        })
                    else:
                        subsets.append({
                            'name': '1',
                            'selector': 'all[]',
                            'layers_number': 2,
                            'thickness': 1.0,
                            'reason': 1.5,
                        })
                op['subsets'] = subsets

            elif op_type in ('boundary_insert', 'remove_cells', 'refine'):
                op['selector'] = self._getThinWall(op_node)

            self.operations.append(op)

    def _syncToXml(self):
        """
        Synchronize current operations to XML node solution_domain/preprocessing.
        The preprocessing node will exist only if operations is nonempty.
        """
        if self.case is None:
            return

        node_prepro = self._getNodePrepro(create=False)

        if not self.operations:
            if node_prepro is not None:
                node_prepro.xmlRemoveNode()
            return

        if node_prepro is None:
            node_prepro = self._getNodePrepro(create=True)

        # Clear existing operation nodes
        for old_op in node_prepro.xmlGetNodeList('operation'):
            old_op.xmlRemoveNode()

        for op in self.operations:
            name = op.get('name', '')
            op_type = op.get('op_type', 'user_defined')
            source = op.get('source', '')
            if source is None:
                source = ''

            op_node = node_prepro.xmlAddChild('operation',
                                              name=name,
                                              op_type=op_type,
                                              source=source)

            # Persist verbosity, visualization, notes
            for tag in ('verbosity', 'visualization', 'notes'):
                val = op.get(tag)
                if val is not None and val != '':
                    op_node.xmlSetData(tag, val)

            if op_type == 'subdivide_warped':
                if 'angle' in op:
                    op_node.xmlSetData('angle', op['angle'])

            elif op_type == 'smoothe':
                if 'smooth_angle' in op:
                    op_node.xmlSetData('smooth_angle', op['smooth_angle'])

            elif op_type == 'face_joining':
                self._removeJoinChildren(op_node)
                self._addJoinSelect(op_node, op)

            elif op_type == 'periodicity':
                self._removeJoinChildren(op_node)
                self._addJoinSelect(op_node, op)
                mode = op.get('mode', 'translation')
                self.updatePeriodicityMode(op_node, mode)
                if mode == 'translation':
                    for d in ('translation_x', 'translation_y', 'translation_z'):
                        if d in op:
                            self.setTranslationDirection(op_node, d, op[d])
                elif mode == 'rotation':
                    if 'rotation_angle' in op:
                        self.setRotationAngle(op_node, op['rotation_angle'])
                    for axis, d in (('axis_x', 'rotation_dx'),
                                    ('axis_y', 'rotation_dy'),
                                    ('axis_z', 'rotation_dz')):
                        if d in op:
                            self.setRotationVector(op_node, axis, op[d])
                    for coord, d in (('invariant_x', 'rotation_x1'),
                                     ('invariant_y', 'rotation_y1'),
                                     ('invariant_z', 'rotation_z1')):
                        if d in op:
                            self.setRotationCenter(op_node, coord, op[d])
                elif mode == 'mixed':
                    for r in range(1, 4):
                        for c in range(1, 5):
                            k = f"matrix_m{r}{c}"
                            txt = f"matrix_{r}{c}"
                            if k in op:
                                self.setTransformationMatrix(op_node, txt, op[k])

            elif op_type in ('extrude', 'boundary_layer'):
                subsets = op.get('subsets', [])
                for idx, s in enumerate(subsets):
                    s_name = str(s.get('name', idx + 1))
                    s_node = op_node.xmlAddChild('subset', name=s_name)
                    s_node.xmlSetData('selector', s.get('selector', 'all[]'))
                    s_node.xmlSetData('layers_number', s.get('layers_number', 2))
                    s_node.xmlSetData('thickness', s.get('thickness', 1.0))
                    s_node.xmlSetData('reason', s.get('reason', 1.5))

            elif op_type in ('boundary_insert', 'remove_cells', 'refine'):
                self._removeThinWallChildren(op_node)
                self._addThinWallSelect(op_node, op.get('selector', 'all[]'))

            else:
                for k, v in op.items():
                    if k not in ('name', 'op_type', 'source', 'verbosity', 'visualization', 'notes') and v is not None and v != '':
                        op_node.xmlSetData(k, v)

    def syncToXml(self):
        """
        Public method to explicitly synchronize operations to XML.
        """
        self._syncToXml()

    def __len__(self):
        return len(self.operations)

    def __iter__(self):
        return iter(self.operations)

    def __getitem__(self, idx):
        return self.operations[idx]

    def _nextOpName(self, op_type='user_defined'):
        """
        Search prior operations of the same type and generate a name of the
        form <optype>_<count>, with count equal to the highest count of
        similar operations plus 1.
        """
        prefix = f"{op_type}_"
        max_count = 0

        for op in self.operations:
            if op.get('op_type') == op_type:
                name = op.get('name', '')
                if name.startswith(prefix):
                    suffix = name[len(prefix):]
                    try:
                        val = int(suffix)
                        if val > max_count:
                            max_count = val
                    except ValueError:
                        pass

        count = max_count + 1

        existing_names = set(op.get('name') for op in self.operations
                             if 'name' in op)
        name = f"{op_type}_{count}"
        while name in existing_names:
            count += 1
            name = f"{op_type}_{count}"

        return name

    def _updateDefault(self):
        """
        Update default operation for next addition.
        """
        if self.operations:
            prev_name = self.operations[-1].get('name', '')
            self.default['source'] = prev_name
            self.default['name'] = self._nextOpName(self.default['op_type'])
        else:
            self.default['source'] = ''
            self.default['name'] = self._nextOpName('user_defined')

    def checkOpType(self, op_type):
        """
        Validate and return the operation type identifier based on type_dict.
        """
        if op_type in self.type_dict:
            return op_type

        valid_keys = [t for t in self.type_dict]
        raise ValueError(
            f"Invalid operation type '{op_type}'. "
            f"Must be one of: {valid_keys}")

    def getOpDescr(self):
        """
        Public method.

        @return: List of available operation types.
        @rtype: C{List} of C{2-tuple}
        """
        return self.type_dict

    def addOp(self, op=None, op_type=None, **kwargs):
        """
        Add a preprocessing operation.
        Each added operation has as source the previous one,
        with a default empty source tag (or 'input') for the first operation.
        If an operation is added following a specified source, the operation
        previously following that source has its source changed to 'name'.
        The operation name is automatically formatted as <optype>_<count>.
        """
        if op_type is not None:
            chosen_op_type = self.checkOpType(op_type)
        elif isinstance(op, str):
            chosen_op_type = self.checkOpType(op)
        elif isinstance(op, dict) and 'op_type' in op:
            chosen_op_type = self.checkOpType(op['op_type'])
        elif 'op_type' in kwargs:
            chosen_op_type = self.checkOpType(kwargs.pop('op_type'))
        else:
            chosen_op_type = 'user_defined'

        if isinstance(op, dict) and 'name' in op:
            chosen_name = op['name']
        elif 'name' in kwargs:
            chosen_name = kwargs.pop('name')
        else:
            chosen_name = self._nextOpName(chosen_op_type)

        if self.operations:
            prev_source = self.operations[-1].get('name', '')
        else:
            prev_source = ''

        if isinstance(op, dict) and 'source' in op:
            chosen_source = op['source']
        elif 'source' in kwargs:
            chosen_source = kwargs.pop('source')
        else:
            chosen_source = prev_source

        if chosen_source is None:
            chosen_source = ''

        new_op = PreproOpNode(self.default)
        if chosen_op_type in DEFAULT_OP_PARAMS:
            new_op.update(DEFAULT_OP_PARAMS[chosen_op_type])
        if isinstance(op, dict):
            new_op.update(op)
        if kwargs:
            new_op.update(kwargs)

        new_op['op_type'] = chosen_op_type
        new_op['name'] = chosen_name
        new_op['source'] = chosen_source

        if chosen_op_type in ('extrude', 'boundary_layer'):
            if 'subsets' in new_op and isinstance(new_op['subsets'], list):
                new_op['subsets'] = [dict(s) for s in new_op['subsets']]
            else:
                new_op['subsets'] = [{
                    'name': '1',
                    'selector': 'all[]',
                    'layers_number': 2,
                    'thickness': 1.0,
                    'reason': 1.5,
                }]
            extrude_keys = ('selector', 'layers_number', 'thickness', 'reason')
            if any(k in kwargs for k in extrude_keys):
                s0 = new_op['subsets'][0]
                for k in extrude_keys:
                    if k in kwargs:
                        s0[k] = kwargs[k]
            for k in extrude_keys:
                new_op.pop(k, None)

        specified_source = new_op.get('source', '')
        if specified_source is None:
            specified_source = ''
        insert_idx = None
        for i, existing_op in enumerate(self.operations):
            existing_source = existing_op.get('source', '')
            if existing_source is None:
                existing_source = ''
            is_match = False
            if specified_source in ('', 'input'):
                if existing_source in ('', 'input'):
                    is_match = True
            else:
                if existing_source == specified_source:
                    is_match = True
            if is_match:
                existing_op['source'] = new_op.get('name')
                if insert_idx is None:
                    insert_idx = i

        if insert_idx is not None:
            self.operations.insert(insert_idx, new_op)
        else:
            self.operations.append(new_op)

        self._updateDefault()
        self._syncToXml()
        return new_op

    def deleteOp(self, idx):
        """
        Remove a preprocessing operation.
        """
        if idx < 0 or idx >= len(self.operations):
            return

        deleted_op = self.operations.pop(idx)
        old_name = deleted_op.get('name')
        new_source = deleted_op.get('source', '')
        if new_source is None:
            new_source = ''

        for op_item in self.operations:
            if op_item.get('source') == old_name:
                op_item['source'] = new_source

        self._updateDefault()
        self._syncToXml()
        return

    def modifyOp(self, idx, key=None, op=None):
        """
        Modify a preprocessing operation.
        """
        if op is None or idx < 0 or idx >= len(self.operations):
            return

        old_name = self.operations[idx].get('name')
        old_source = self.operations[idx].get('source', '')
        if old_source is None:
            old_source = ''

        if key is None:
            if isinstance(op, dict):
                self.operations[idx].update(op)
            else:
                self.operations[idx] = PreproOpNode(op)
        elif key == 'op_type':
            if isinstance(op, dict):
                val = op.get('op_type', self.operations[idx].get('op_type'))
            else:
                val = op
            self.operations[idx]['op_type'] = val
        else:
            if isinstance(op, dict) and key in op:
                self.operations[idx][key] = op[key]
            else:
                self.operations[idx][key] = op

        new_name = self.operations[idx].get('name')
        if old_name and new_name and old_name != new_name:
            for op_item in self.operations:
                if op_item != self.operations[idx]:
                    if op_item.get('source') == old_name:
                        op_item['source'] = new_name
            if self.default.get('source') == old_name:
                self.default['source'] = new_name

        new_source = self.operations[idx].get('source', '')
        if new_source is None:
            new_source = ''
        if new_source != old_source:
            for op_item in self.operations:
                if op_item != self.operations[idx]:
                    op_src = op_item.get('source', '')
                    if op_src is None:
                        op_src = ''
                    is_match = False
                    if new_source in ('', 'input'):
                        if op_src in ('', 'input'):
                            is_match = True
                    else:
                        if op_src == new_source:
                            is_match = True
                    if is_match:
                        op_item['source'] = self.operations[idx].get('name')

        self._updateDefault()
        self._syncToXml()

    def moveOp(self, old_idx, new_idx, rechain=True):
        """
        Move operation from old_idx to new_idx in pipeline.
        If rechain is True, updates sources to reflect the new pipeline order.
        """
        if not (0 <= old_idx < len(self.operations) and
                0 <= new_idx < len(self.operations)):
            return False

        op = self.operations.pop(old_idx)
        self.operations.insert(new_idx, op)

        if rechain:
            for i, operation in enumerate(self.operations):
                if i == 0:
                    operation['source'] = ''
                else:
                    operation['source'] = self.operations[i - 1]['name']

        self._updateDefault()
        self._syncToXml()
        return True

    def getOpCount(self):
        """
        Return number of operations in pipeline.
        """
        return len(self.operations)

    def getOp(self, idx):
        """
        Return operation at index in pipeline.
        """
        if 0 <= idx < len(self.operations):
            return self.operations[idx]
        else:
            return None

    def getOpByName(self, name):
        """
        Return operation with given name in pipeline.
        """
        for op in self.operations:
            if op.get('name') == name:
                return op
        return None

    def getExtrudeSubsets(self, op_idx):
        """
        Return the list of subsets for extrusion operation at index op_idx.
        """
        op = self.getOp(op_idx)
        if op is None or op.get('op_type') not in ('extrude', 'boundary_layer'):
            return []
        if 'subsets' not in op:
            op['subsets'] = []
        return op['subsets']

    def getExtrudeSubsetsCount(self, op_idx):
        """
        Return count of subsets for extrusion operation at index op_idx.
        """
        return len(self.getExtrudeSubsets(op_idx))

    def getExtrudeSubset(self, op_idx, subset_idx):
        """
        Return subset dictionary at subset_idx for extrusion op at op_idx.
        """
        subsets = self.getExtrudeSubsets(op_idx)
        if 0 <= subset_idx < len(subsets):
            return subsets[subset_idx]
        return None

    def addExtrudeSubset(self, op_idx, subset=None):
        """
        Add a subset to extrusion operation at op_idx.
        """
        op = self.getOp(op_idx)
        if op is None or op.get('op_type') not in ('extrude', 'boundary_layer'):
            return None
        if 'subsets' not in op:
            op['subsets'] = []
        if subset is None:
            name = str(len(op['subsets']) + 1)
            subset = {
                'name': name,
                'selector': 'all[]',
                'layers_number': 2,
                'thickness': 1.0,
                'reason': 1.5,
            }
        else:
            subset = dict(subset)
            if 'name' not in subset:
                subset['name'] = str(len(op['subsets']) + 1)
        op['subsets'].append(subset)
        self._syncToXml()
        return subset

    def deleteExtrudeSubset(self, op_idx, subset_idx):
        """
        Delete a subset from extrusion operation at op_idx.
        """
        op = self.getOp(op_idx)
        if op is None or op.get('op_type') not in ('extrude', 'boundary_layer'):
            return
        if 'subsets' in op and 0 <= subset_idx < len(op['subsets']):
            del op['subsets'][subset_idx]
            for i, s in enumerate(op['subsets']):
                s['name'] = str(i + 1)
            self._syncToXml()

    def setExtrudeSubsetParam(self, op_idx, subset_idx, param, value):
        """
        Set parameter on subset at subset_idx for extrusion op at op_idx.
        """
        s = self.getExtrudeSubset(op_idx, subset_idx)
        if s is not None:
            s[param] = value
            self._syncToXml()

    getSubsets = getExtrudeSubsets
    getSubsetsCount = getExtrudeSubsetsCount
    getSubset = getExtrudeSubset
    addSubset = addExtrudeSubset
    deleteSubset = deleteExtrudeSubset
    setSubsetParam = setExtrudeSubsetParam

    def getOperations(self):
        """
        Return list of operations.
        """
        return self.operations


# Alias for compatibility
PreproPipelineMode = PreproPipelineModel
PreproOperationsMixin = PreproOperationsPipeline


#-------------------------------------------------------------------------------
# Class SolutionDomainModel
#-------------------------------------------------------------------------------

class SolutionDomainModel(MeshModel, Model, PreproOperationsPipeline):
    """
    This class allow to call function for fill saturne running file (lance)
    """

    def __init__(self, case):
        """
        Simple constructor.
        """
        self.case = case

        self.node_ecs        = self.case.xmlGetNode('solution_domain')
        self.node_meshes     = self.node_ecs.xmlInitNode('meshes_list')
        self.node_cut        = self.node_ecs.xmlInitNode('faces_cutting')
        self.node_smooth     = self.node_ecs.xmlInitNode('mesh_smoothing')
        self.node_join       = self.node_ecs.xmlInitNode('joining')
        self.node_perio      = self.node_ecs.xmlInitNode('periodicity')
        self.node_thinwall   = self.node_ecs.xmlInitNode('thin_walls')

        node_ext = self.node_ecs.xmlGetNode('extrusion')
        if node_ext is not None:
            from code_saturne.model.XMLinitialize import XMLinit
            XMLinit(self.case)._backwardCompatibilitySolutionDomain()

        self.node_mgt = self.case.xmlInitNode('calculation_management')

        self.pipeline = PreproPipelineModel(self.case)


    def getPreproPipeline(self):
        """
        Return the preprocessing pipeline model.
        """
        return self.pipeline


#************************* Private methods *****************************

    def defaultValues(self):
        """
        Return a dictionary with default values
        """
        defvalue = {}
        defvalue['cutting_status'] = "off"
        defvalue['smooth_status']  = "off"
        defvalue['select_status']  = "off"
        defvalue['selector']       = "all[]"
        defvalue['fraction']       = 0.1
        defvalue['plane']          = 25.0
        defvalue['verbosity']      = 1
        defvalue['visualization']  = 1
        defvalue['angle']          = 0.01
        defvalue['smooth_angle']   = 25.
        defvalue['syrth_status']   = "off"
        defvalue['syrth_mesh_2d']  = "off"
        defvalue['sim_status']     = "on"
        defvalue['verif_mail']     = "on"
        defvalue['dir_cas']        = "default_case"
        defvalue['poly_status']    = "off"
        defvalue['perio_mode']     = "translation"
        defvalue['transfo_val']    = 0.0
        defvalue['layer']          = 2
        defvalue['thickness']      = 1.0
        defvalue['reason']         = 1.5
        defvalue['mesh_origin']    = "mesh_import"

        return defvalue

    def defaultValuesCartesian(self):
        """
        Return a dictionary with default values
        """
        d = {"ncells": "1",
             "min": "0.0",
             "max": "1.0",
             "prog": "1.0",
             "law": "constant"}

        return d

    def _getMeshNode(self, mesh):
        """
        Public method. Return the node matching a mesh.
        """
        nodeList = self.node_meshes.xmlGetNodeList('mesh', 'name')
        for node in nodeList:
            name = node['name']
            path = node['path']
            if path == '':
                path = None
            if (name, path) == mesh:
                return node

        msg = "There is an error: this value " + str(mesh) + "\n"\
            "is not in list " + str(nodeList) + "\n"
        raise ValueError(msg)


#To follow : private methods to get or put faces
#================================================

    def _getJoinNode(self, join_id):
        """
        Get node for a given joining
        """
        if hasattr(join_id, 'xmlGetString') or hasattr(join_id, 'xmlGetChildNode'):
            return join_id

        node = None
        listNode = self.node_join.xmlGetNodeList('face_joining')
        if isinstance(join_id, int):
            if 0 <= join_id < len(listNode):
                node = listNode[join_id]
        elif isinstance(join_id, str):
            node = self.node_join.xmlGetNode('face_joining', name=join_id)
            if node:
                return node
            try:
                idx = int(join_id) - 1
                if 0 <= idx < len(listNode):
                    node = listNode[idx]
            except ValueError:
                pass

        return node

    def _updateJoinSelectionNumbers(self):
        """
        Update names of join selection
        """
        listNode = self.node_join.xmlGetNodeList('face_joining')
        i = 0
        for node in listNode:
            i = i + 1
            if int(node['name']) > i:
                node['name'] = str(i)


#To follow : private methods to get or put thin wall
#===================================================

    def _getThinWallNode(self, thin_id):
        """
        Get node for a given thin wall
        """
        if hasattr(thin_id, 'xmlGetString') or hasattr(thin_id, 'xmlGetChildNode'):
            return thin_id

        node = None
        listNode = self.node_thinwall.xmlGetNodeList('thin_wall')
        if isinstance(thin_id, int):
            if 0 <= thin_id < len(listNode):
                node = listNode[thin_id]
        elif isinstance(thin_id, str):
            node = self.node_thinwall.xmlGetNode('thin_wall', name=thin_id)
            if node:
                return node
            try:
                idx = int(thin_id) - 1
                if 0 <= idx < len(listNode):
                    node = listNode[idx]
            except ValueError:
                pass

        return node

    def _updateThinWallSelectionNumbers(self):
        """
        Update names of join selection
        """
        listNode = self.node_thinwall.xmlGetNodeList('thin_wall')
        i = 0
        for node in listNode:
            i = i + 1
            if int(node['name']) > i:
                node['name'] = str(i)


#To follow : private methods for periodicity:
#===========================================

    def _getPerioNode(self, perio_id):
        """
        Get node for a given periodicity
        """
        if hasattr(perio_id, 'xmlGetString') or hasattr(perio_id, 'xmlGetChildNode'):
            return perio_id

        node = None
        listNode = self.node_perio.xmlGetNodeList('face_periodicity')
        if isinstance(perio_id, int):
            if 0 <= perio_id < len(listNode):
                node = listNode[perio_id]
        elif isinstance(perio_id, str):
            node = self.node_perio.xmlGetNode('face_periodicity', name=perio_id)
            if node:
                return node
            try:
                idx = int(perio_id) - 1
                if 0 <= idx < len(listNode):
                    return listNode[idx]
            except ValueError:
                pass

        return node

    def _updatePerioSelectionNumbers(self):
        """
        Update names of periodicity selections
        """
        listNode = self.node_perio.xmlGetNodeList('face_periodicity')
        i = 0
        for node in listNode:
            i = i + 1
            if int(node['name']) > i:
                node['name'] = str(i)


#************************* Methods callable by users*****************************

# Methods to manage mesh choice (mesh_input, mesh import or cartesian
#======================================

    @Variables.noUndo
    def getMeshOrigin(self):
        """
        Public method. Return the kind of mesh to use (preprocessed, to import
        or cartesian generated by the code.
        """
        mesh_origin = self.node_ecs.xmlGetNode('mesh_origin')
        if mesh_origin:
            return mesh_origin['choice']
        else:
            mi = self.getMeshInput()
            if mi:
                return 'mesh_input'
            else:
                return 'mesh_import'

    @Variables.undoLocal
    def setMeshOrigin(self, choice):

        if choice != 'mesh_input':
            self.delMeshInput()

        if choice != 'mesh_cartesian':
            n = self.node_ecs.xmlGetNode('mesh_cartesian')
            if n:
                n.xmlRemoveNode()

        if choice != 'mesh_import':
            for m in self.getMeshList():
                self.delMesh(m)

        if choice in ('mesh_input', 'mesh_cartesian'):
            node = self.node_ecs.xmlInitNode('mesh_origin', 'choice')
            node['choice'] = choice

        else:
            # choice = 'mesh_import'
            node = self.node_ecs.xmlGetNode('mesh_origin', 'choice')
            if node:
                node.xmlRemoveNode()


# Methods to manage the cartesian mesh
#======================================

    @Variables.noUndo
    def getCartesianParam(self, d, p):

        if self.getMeshOrigin() != 'mesh_cartesian':
            return None

        node = self.node_ecs.xmlGetNode('mesh_cartesian')
        val = None
        if node:
            n = node.xmlGetChildNode(d)
            if n:
                if p in n.xmlGetAttributeDictionary():
                    val = n[p]

        if val is None:
            val = self.defaultValuesCartesian()[p]

        return val


    @Variables.undoLocal
    def setCartesianParam(self, d, p, val):

        node = self.node_ecs.xmlGetNode('mesh_cartesian')
        if node is None:
            node = self.node_ecs.xmlInitNode('mesh_cartesian')

        n = node.xmlGetChildNode(d)
        if n is None:
            n = node.xmlInitNode(d)

        n[p] = val


# Methods to manage the mesh_input path
#======================================

    @Variables.noUndo
    def getMeshInput(self):
        """
        Public method. Return the mesh_input file or directory path.
        """
        mesh_input = self.node_ecs.xmlGetNode('mesh_input', 'path')
        if mesh_input:
            return mesh_input['path']
        else:
            return None


    @Variables.undoLocal
    def delMeshInput(self):
        """
        Public method. Delete node for mesh_input named "mesh_input" in xml file
        """
        node = self.node_ecs.xmlGetNode('mesh_input', 'path')
        if node != None:
            node.xmlRemoveNode()


    @Variables.undoLocal
    def setMeshInput(self, mesh_input):
        """
        Public method. Add mesh_input path name in xml file.
        """

        if mesh_input == '':
            mesh_input = None

        node = self.node_ecs.xmlInitNode('mesh_input', 'path')
        if mesh_input:
            node['path'] = mesh_input
            if self.getRunType() == 'none':
                self.setRunType('mesh preprocess')
        else:
            node.xmlRemoveNode()


# Methods to manage meshes :
#=========================

    @Variables.undoLocal
    def addMesh(self, mesh):
        """
        Public method. Add mesh name in xml file.
        """
        self.isNotInList(mesh, self.getMeshList())

        if mesh[1] != None:
            self.node_meshes.xmlInitNode('mesh', name=mesh[0], path=mesh[1])
        else:
            self.node_meshes.xmlInitNode('mesh', name=mesh[0])


    @Variables.undoLocal
    def delMesh(self, mesh):
        """
        Public method. Delete node for mesh named "mesh" in xml file
        """
        node = self._getMeshNode(mesh)
        node.xmlRemoveNode()


    def getMeshList(self):
        """
        Public method. Return the meshes name list already put in the case.
        """
        meshList = []
        nodeList = self.node_meshes.xmlGetNodeList('mesh', 'name')
        for node in nodeList:
            name = node['name']
            path = node['path']
            if path == '':
                path = None
            meshList.append((name, path))
        return meshList


    @Variables.undoLocal
    def setMeshFormat(self, mesh, format):
        """
        Public method. Set the mesh format.
        """
        node = self._getMeshNode(mesh)
        if not format or format == MeshModel().getMeshFormat(mesh[0]):
            del node['format']
        else:
            node['format'] = format


    @Variables.noUndo
    def getMeshFormat(self, mesh):
        """
        Public method. Return the mesh format recorded in the case.
        """
        node = self._getMeshNode(mesh)
        fmt = node['format']
        if not fmt:
            fmt = MeshModel().getMeshFormat(mesh[0])
        return fmt


    @Variables.undoLocal
    def setMeshNumbers(self, mesh, num):
        """
        Public method. Set the mesh number(s).
        """
        node = self._getMeshNode(mesh)
        if not num:
            del node['num']
        else:
            node['num'] = num


    @Variables.noUndo
    def getMeshNumbers(self, mesh):
        """
        Public method. Return the mesh number recorded in the case.
        """
        node = self._getMeshNode(mesh)
        return node['num']


    @Variables.undoLocal
    def setMeshGroupCells(self, mesh, grp_cel):
        """
        Public method. Put the grp-cel option.
        """
        node = self._getMeshNode(mesh)
        self.isInList(grp_cel, ('off', 'section', 'zone'))

        if grp_cel == "off":
            del node['grp_cel']
        else:
            node['grp_cel'] = grp_cel


    @Variables.undoLocal
    def setMeshDiscardBadCells(self, mesh, discard_bad_cells):
        """
        Sets the --discard-bad-cells option
        """
        node = self._getMeshNode(mesh)

        if discard_bad_cells == False:
            del node['discard_bad_cells']
        else:
            node['discard_bad_cells'] = 'on'


    @Variables.noUndo
    def getMeshDiscardBadCells(self, mesh):
        """
        Returns the --discard-bad-cells option
        """
        node = self._getMeshNode(mesh)
        discard_bad_cells = False
        if node['discard_bad_cells'] == 'on':
            discard_bad_cells = True
        return discard_bad_cells


    @Variables.undoLocal
    def setMeshReorient(self, mesh, reorient):
        """
        Public method. Put the grp-cel option.
        """
        node = self._getMeshNode(mesh)

        if reorient == False:
            del node['reorient']
        else:
            node['reorient'] = 'on'


    @Variables.noUndo
    def getMeshReorient(self, mesh):
        """
        Public method. Return the mesh 'grp-cel' sub-option recorded in the case.
        """
        node = self._getMeshNode(mesh)
        reorient = False
        if node['reorient'] == 'on':
            reorient = True
        return reorient


    @Variables.noUndo
    def getMeshGroupCells(self, mesh):
        """
        Public method. Return the mesh 'grp-cel' sub-option recorded in the case.
        """
        return self.__getMeshGroup(mesh, 'grp_cel')


    @Variables.undoLocal
    def setMeshGroupFaces(self, mesh, grp_fac):
        """
        Public method. Put the 'grp-fac' sub-option.
        """
        node = self._getMeshNode(mesh)
        self.isInList(grp_fac, ('off', 'section', 'zone'))

        if grp_fac == "off":
            del node['grp_fac']
        else:
            node['grp_fac'] = grp_fac


    @Variables.noUndo
    def getMeshGroupFaces(self, mesh):
        """
        Public method. Return the mesh 'grp_fac' option recorded in the case.
        """
        return self.__getMeshGroup(mesh, 'grp_fac')


    def __getMeshGroup(self, mesh, group):
        """
        Private method. Return the mesh 'grp_fac' or 'grp_cel' sub-option recorded in the case.
        """
        node = self._getMeshNode(mesh)
        grp = node[group]
        if grp is None:
            grp = 'off'
        return grp


    @Variables.noUndo
    def getMeshDir(self):
        """
        Public method. Return the meshdir directory name.
        """
        meshnode = self.node_meshes.xmlGetNode('meshdir', 'name')
        if meshnode != None:
            meshdir = meshnode['name']
            if not os.path.isabs(meshdir):
                meshdir = os.path.join(self.case['case_path'], meshdir)
            meshdir = os.path.abspath(meshdir)
            return meshdir
        else:
            return None


    @Variables.undoLocal
    def setMeshDir(self, mesh_dir):
        """
        Public method. Add mesh name in xml file.
        """

        case_dir = self.case['case_path']

        if mesh_dir:
            if not os.path.isabs(mesh_dir):
                mesh_dir = os.path.join(case_dir, mesh_dir)
            mesh_dir = os.path.abspath(mesh_dir)

        node = self.node_meshes.xmlInitNode('meshdir', 'name')
        if mesh_dir:
            study_dir = os.path.split(case_dir)[0]
            node['name'] = RelOrAbsPath(mesh_dir, case_dir)
        else:
            node.xmlRemoveNode()

        old_mesh_dir = self.case['mesh_path']
        self.case['mesh_path'] = mesh_dir

        nodeList = self.node_meshes.xmlGetNodeList('mesh', 'name')
        for node in nodeList:
            name = node['name']
            path = node['path']
            # Rebuild absolute name
            if path != None and path !='':
                name = os.path.join(path, name)
            if not os.path.isabs(name) and old_mesh_dir != None:
                name = os.path.join(old_mesh_dir, name)
            # Split components
            if os.path.isfile(name):
                path = os.path.dirname(name)
                if mesh_dir != None:
                    index = path.find(mesh_dir)
                    if index == 0:
                        path = path[len(mesh_dir)+1:]
                if len(path) > 0:
                    node['path'] = path
                else:
                    del node['path']



# Methods to manage status of all main tags :
#==========================================

    @Variables.noUndo
    def getCutStatus(self):
        """
        Get status on tag "faces_cutting" from xml file
        """
        status = self.node_cut['status']
        if not status:
            status = self.defaultValues()['cutting_status']
            self.setCutStatus(status)
        return status


    @Variables.undoLocal
    def setCutStatus(self, status):
        """
        Put status on tag "faces_cutting" in xml file
        """
        self.isOnOff(status)
        self.node_cut['status'] = status


    @Variables.undoLocal
    def setCutAngle(self, var):
        """
        input '--cut_warped_faces' parameter.
        """
        self.isGreaterOrEqual(var, 0.0)
        if var != self.defaultValues()['angle']:
            self.node_cut.xmlSetData('warp_angle_max', var)
        else:
            self.node_cut.xmlRemoveChild('warp_angle_max')


    @Variables.noUndo
    def getCutAngle(self):
        """
        get '--cut_warped_faces' parameters.
        """
        angle = self.node_cut.xmlGetDouble('warp_angle_max')
        if angle is None:
            angle = self.defaultValues()['angle']
        return angle


    @Variables.noUndo
    def getSmoothingStatus(self):
        """
        Get status on tag "mesh_smoothing" from xml file
        """
        status = self.node_smooth['status']
        if not status:
            status = self.defaultValues()['smooth_status']
            self.setSmoothingStatus(status)
        return status


    @Variables.undoLocal
    def setSmoothingStatus(self, status):
        """
        Put status on tag "mesh_smoothing" in xml file
        """
        self.isOnOff(status)
        self.node_smooth['status'] = status


    @Variables.undoLocal
    def setSmoothAngle(self, var):
        """
        input '--mesh_smoothing' parameter.
        """
        self.isGreaterOrEqual(var, 0.0)
        self.isLowerOrEqual(var, 90.0)
        if var != self.defaultValues()['smooth_angle']:
            self.node_smooth.xmlSetData('smooth_angle', var)
        else:
            self.node_smooth.xmlRemoveChild('smooth_angle')


    @Variables.noUndo
    def getSmoothAngle(self):
        """
        get '--mesh_smoothing' parameters.
        """
        angle = self.node_smooth.xmlGetDouble('smooth_angle')
        if angle is None:
            angle = self.defaultValues()['smooth_angle']
        return angle


# Methods to manage periodicity :
#==============================

    @Variables.noUndo
    def getPeriodicSelectionsCount(self):
        """
        Public method.

        @return: number of periodic faces selections
        @rtype: C{int}
        """
        return len(self.node_perio.xmlGetNodeList('face_periodicity'))


    @Variables.noUndo
    def getPeriodicityMode(self, perio_id):
        """
        Public method.

        @type perio_id: C{int}, C{str}, or C{XMLElement}
        @param perio_id: id, name, or node of the periodic boundary
        @return: mode of transformation of periodic boundary
        @rtype: C{str}
        """
        return super().getPeriodicityMode(perio_id)


    @Variables.undoGlobal
    def updatePeriodicityMode(self, perio_id, mode):
        """
        Public method.

        Update transformation mode from a periodic boundary
        """
        return super().updatePeriodicityMode(perio_id, mode)


    @Variables.undoGlobal
    def deletePeriodicity(self, perio_id):
        """
        Public method.

        Delete a transformation in periodic boundary.
        """
        return super().deletePeriodicity(perio_id)


    @Variables.noUndo
    def getTranslationDirection(self, perio_id):
        """
        Public method.

        Get values of translation for periodic translation
        """
        return super().getTranslationDirection(perio_id)


    @Variables.noUndo
    def getPeriodicityValue(self, perio_id, transformation, tag):
        """
        Get one value ('translation_x', 'axis_x', 'angle', 'invariant_x',
        'matrix_11', ...) of the 'translation', 'rotation' or 'mixed'
        transformation of a periodicity
        """
        self.isInList(transformation, ('translation', 'rotation', 'mixed'))

        node = self._getPerioNode(perio_id)

        n = node.xmlGetChildNode(transformation)
        return n.xmlGetString(tag)


    @Variables.undoLocal
    def setTranslationDirection(self, perio_id, dir, valcoor):
        """
        Put values of translation for periodic translation
        """
        return super().setTranslationDirection(perio_id, dir, valcoor)


    @Variables.noUndo
    def getRotationDirection(self, perio_id):
        """
        Get values for director vector rotation for periodic translation
        """
        return super().getRotationDirection(perio_id)


    @Variables.undoLocal
    def setRotationVector(self, perio_id, dir, valcoor):
        """
        Put values for director vector rotation for periodic translation
        """
        return super().setRotationVector(perio_id, dir, valcoor)


    @Variables.noUndo
    def getRotationAngle(self, perio_id):
        """
        Get angle for rotation for periodic rotation
        """
        return super().getRotationAngle(perio_id)


    @Variables.undoLocal
    def setRotationAngle(self, perio_id, angle):
        """
        Put angle for rotation for periodic rotation
        """
        return super().setRotationAngle(perio_id, angle)


    @Variables.noUndo
    def getRotationCenter(self, perio_id):
        """
        Get coordinates of center of rotation for periodic transformation
        """
        return super().getRotationCenter(perio_id)


    @Variables.undoGlobal
    def setRotationCenter(self, perio_id, pos, val):
        """
        Put coordinates of center of rotation for periodic transformation
        """
        return super().setRotationCenter(perio_id, pos, val)


    @Variables.noUndo
    def getTransformationMatrix(self, perio_id):
        """
        Get values of matrix of rotation for periodic transformation
        """
        return super().getTransformationMatrix(perio_id)


    @Variables.undoGlobal
    def setTransformationMatrix(self, perio_id, pos, val):
        """
        Put values of matrix of rotation for periodic transformation
        """
        return super().setTransformationMatrix(perio_id, pos, val)


    @Variables.undoGlobal
    def addPeriodicFaces(self, select):
        """
        Add faces selection for periodic transformation.
        Select is a dictionary with 'selector', 'fraction', 'plane', 'verbosity', 'visualization'
        """
        nb = self.getPeriodicSelectionsCount()
        name = str(nb + 1)
        node = self.node_perio.xmlAddChild('face_periodicity', mode="", name=name)
        self._addJoinSelect(node, select)
        self.updatePeriodicityMode(node, 'translation')


    @Variables.noUndo
    def getPeriodicFaces(self, perio_id):
        """
        Public method.

        @return: faces selection for given periodic transformation
        @rtype: C{dictionary}
        """
        return super().getPeriodicFaces(perio_id)


    @Variables.undoGlobal
    def replacePeriodicFaces(self, perio_id, select):
        """
        Replace values of faces selection for periodic transformation, by select
        """
        return super().replacePeriodicFaces(perio_id, select)


# Methods to manage faces :
#========================

    @Variables.noUndo
    def getJoinSelectionsCount(self):
        """
        Public method.

        @return: number of join faces selections
        @rtype: C{int}
        """
        return len(self.node_join.xmlGetNodeList('face_joining'))


    @Variables.undoGlobal
    def addJoinFaces(self, select):
        """
        Add faces selection for face joining.
        Select is a dictionary with 'selector', 'fraction', 'plane', 'verbosity', 'visualization'
        """
        nb = self.getJoinSelectionsCount()
        name = str(nb +1)
        node = self.node_join.xmlAddChild('face_joining', name=name)
        self._addJoinSelect(node, select)


    @Variables.noUndo
    def getJoinFaces(self, join_id):
        """
        Return faces selection named 'number' for face joining .
        """
        node = self._getJoinNode(join_id)
        return self._getFaces(node)


    @Variables.undoGlobal
    def replaceJoinFaces(self, join_id, select):
        """
        Replace values of faces selection named 'number' for face joining, by select
        """
        node = self._getJoinNode(join_id)
        self._removeJoinChildren(node)
        self._addJoinSelect(node, select)


    @Variables.undoGlobal
    def deleteJoinFaces(self, join_id):
        """
        Delete faces selection named 'number' for face joining
        """
        node = self._getJoinNode(join_id)
        node.xmlRemoveNode()
        if join_id < self.getJoinSelectionsCount():
            self._updateJoinSelectionNumbers()


# Methods to manage thin wall :
#==============================

    @Variables.noUndo
    def getThinWallSelectionsCount(self):
        """
        Public method.

        @return: number of thin wall selections
        @rtype: C{int}
        """
        return len(self.node_thinwall.xmlGetNodeList('thin_wall'))


    @Variables.undoGlobal
    def addThinWall(self):
        """
        Add faces selection for thin wall.
        Select is a dictionary with 'id', 'visualization'
        """
        nb = self.getThinWallSelectionsCount()
        name = str(nb +1)
        node = self.node_thinwall.xmlAddChild('thin_wall', name=name)
        select = self.defaultValues()['selector']
        self._addThinWallSelect(node, select)


    @Variables.noUndo
    def getThinWall(self, thin_id):
        """
        Return faces selection named 'number' for thin wall.
        """
        node = self._getThinWallNode(thin_id)
        return node.xmlGetString('selector')


    @Variables.undoGlobal
    def replaceThinWall(self, thin_id, select):
        """
        Replace values of faces selection named 'number' for thin wall, by select
        """
        node = self._getThinWallNode(thin_id)
        self._removeThinWallChildren(node)
        self._addThinWallSelect(node, select)


    @Variables.undoGlobal
    def deleteThinWall(self, thin_id):
        """
        Delete faces selection named 'number' for thin wall
        """
        node = self._getThinWallNode(thin_id)
        node.xmlRemoveNode()
        if thin_id < self.getThinWallSelectionsCount():
            self._updateThinWallSelectionNumbers()


# Methods to manage extrude :
#==============================
    def _getExtrudeOp(self, create=False):
        for op in self.pipeline.operations:
            if op.get('op_type') == 'extrude':
                return op
        if create:
            return self.pipeline.addOp(op_type='extrude')
        return None

    def _getExtrudeSubset(self, ext_id):
        op = self._getExtrudeOp(create=False)
        if op is not None and 'subsets' in op:
            subsets = op['subsets']
            if 0 <= ext_id < len(subsets):
                return subsets[ext_id]
        return None

    @Variables.noUndo
    def getExtrudeSelectionsCount(self):
        """
        Public method.

        @return: number of extrude selections
        @rtype: C{int}
        """
        op = self._getExtrudeOp(create=False)
        if op is not None and 'subsets' in op:
            return len(op['subsets'])
        return 0

    @Variables.undoGlobal
    def addExtrude(self):
        """
        Add faces selection for extrude.
        """
        op = self._getExtrudeOp(create=True)
        idx = self.pipeline.operations.index(op)
        return self.pipeline.addExtrudeSubset(idx)

    @Variables.noUndo
    def getExtrudeSelector(self, thin_id):
        """
        Return faces selection named 'number' for extrude.
        """
        s = self._getExtrudeSubset(thin_id)
        return s['selector'] if s else "all[]"

    @Variables.undoGlobal
    def setExtrudeSelector(self, thin_id, select):
        """
        Replace values of faces selection named 'number' for extrude, by select
        """
        op = self._getExtrudeOp(create=False)
        if op is not None:
            idx = self.pipeline.operations.index(op)
            self.pipeline.setExtrudeSubsetParam(idx, thin_id, 'selector', select)

    @Variables.noUndo
    def getExtrudeLayer(self, thin_id):
        """
        Return layers count for extrude.
        """
        s = self._getExtrudeSubset(thin_id)
        return str(s['layers_number']) if s else "2"

    @Variables.undoGlobal
    def setExtrudeLayer(self, thin_id, select):
        """
        Replace layers count for extrude.
        """
        op = self._getExtrudeOp(create=False)
        if op is not None:
            idx = self.pipeline.operations.index(op)
            self.pipeline.setExtrudeSubsetParam(idx, thin_id, 'layers_number', int(select))

    @Variables.noUndo
    def getExtrudeThickness(self, thin_id):
        """
        Return thickness for extrude.
        """
        s = self._getExtrudeSubset(thin_id)
        return str(s['thickness']) if s else "1.0"

    @Variables.undoGlobal
    def setExtrudeThickness(self, thin_id, select):
        """
        Replace thickness for extrude.
        """
        op = self._getExtrudeOp(create=False)
        if op is not None:
            idx = self.pipeline.operations.index(op)
            self.pipeline.setExtrudeSubsetParam(idx, thin_id, 'thickness', float(select))

    @Variables.noUndo
    def getExtrudeReason(self, thin_id):
        """
        Return reason for extrude.
        """
        s = self._getExtrudeSubset(thin_id)
        return str(s['reason']) if s else "1.5"

    @Variables.undoGlobal
    def setExtrudeReason(self, thin_id, select):
        """
        Replace reason for extrude.
        """
        op = self._getExtrudeOp(create=False)
        if op is not None:
            idx = self.pipeline.operations.index(op)
            self.pipeline.setExtrudeSubsetParam(idx, thin_id, 'reason', float(select))

    @Variables.undoGlobal
    def deleteExtrude(self, thin_id):
        """
        Delete faces selection for extrude.
        """
        op = self._getExtrudeOp(create=False)
        if op is not None:
            idx = self.pipeline.operations.index(op)
            self.pipeline.deleteExtrudeSubset(idx, thin_id)


    # Methods to manage run type
    #===========================

    @Variables.noUndo
    def getRunType(self):
        """
        Get run type.
        """
        val = self.node_mgt.xmlGetString('run_type')

        if not val:
            val = 'standard'

        self.case['run_type'] = val

        return val


    @Variables.undoLocal
    def setRunType(self, run):
        """
        Set run type.
        """
        self.isInList(run, ('none', 'mesh preprocess', 'mesh quality', 'standard'))
        if run != 'standard':
            self.node_mgt.xmlSetData('run_type', run)
        else:
            node = self.node_mgt.xmlInitNode('run_type')
            node.xmlRemoveNode()

        self.case['run_type'] = run


    # Methods to manage mesh saving behavior
    #=======================================

    @Variables.noUndo
    def getMeshSaveOnModify(self):
        """
        Get save on preprocess/modify option.
        """

        val = True
        if self.node_ecs:
            s = self.node_ecs.xmlGetString('save_mesh_if_modified')
            if str(s) == 'no':
                val = False

        return val


    @Variables.undoLocal
    def setMeshSaveOnModify(self, val):
        """
        Set run type.
        """
        if val == False:
            self.node_ecs.xmlSetData('save_mesh_if_modified', 'no')
        else:
            node = self.node_ecs.xmlGetNode('save_mesh_if_modified')
            if node:
                node.xmlRemoveNode()


#-------------------------------------------------------------------------------
# SolutionDomain Model test case
#-------------------------------------------------------------------------------

class SolutionDomainTestCase(ModelTest):
    """
    """
    def checkSolutionDomainInstantiation(self):
        """ Check whether the SolutionDomainModel class could be instantiated """
        model = None
        model = SolutionDomainModel(self.case)
        assert model != None, 'Could not instantiate SolutionDomainModel'

    def checkAddDelMeshandGetMeshList(self):
        """ Check whether the meshes could be added and deleted and list of meshes could be got """
        mdl = SolutionDomainModel(self.case)
        mdl.addMesh('fdc','des')
        mdl.addMesh('pic','des')
        mdl.addMesh('down','des')
        mdl.addMesh('up','des')
        doc = '<meshes_list>'\
                '<mesh format="des" name="fdc"/>'\
                '<mesh format="des" name="pic"/>'\
                '<mesh format="des" name="down"/>'\
                '<mesh format="des" name="up"/>'\
                '</meshes_list>'
        assert mdl.node_meshes == self.xmlNodeFromString(doc), \
            'Could not add meshes in SolutionDomainModel'
        mdl.delMesh('down')
        assert mdl.getMeshList() == ['fdc','pic','up'],\
            'Could not get mesh list'


    def checkSetandGetCutStatusAndAngleValue(self):
        """ Check whether the status of node cut and value of angle could be set and got"""
        mdl = SolutionDomainModel(self.case)
        mdl.setCutStatus('on')
        doc1 = '''<faces_cutting status="on"/>'''

        assert mdl.node_cut == self.xmlNodeFromString(doc1), \
            'Could not set status of faces_cutting'
        assert mdl.getCutStatus() == 'on',\
            'Could not get status of faces_cutting'

        mdl.setCutAngle(90.)
        doc2 = '''<faces_cutting status="on">
                    <warp_angle_max>90</warp_angle_max>
                  </faces_cutting>'''

        assert mdl.node_cut == self.xmlNodeFromString(doc2), \
            'Could not set angle for faces_cutting'
        assert mdl.getCutAngle() == 90, \
            'Could not get angle for faces_cutting'


    def checkgetPeriodicSelectionsCount(self):
        """ Check whether the number of periodicities could be got"""
        select = {}
        select['selector'] = '1 or 2 or 3 or toto'
        select['fraction'] = '0.1'
        select['plane'] = '20'
        select['verbosity'] = 1
        select['visualization'] = 1
        mdl = SolutionDomainModel(self.case)
        mdl.addPeriodicFaces(select)
        mdl.addPeriodicFaces(select)
        doc ='''<face_periodicity mode="translation" name="1">
                      <translation>
                            <translation_x>0</translation_x>
                            <translation_y>0</translation_y>
                            <translation_z>0</translation_z>
                      </translation>
                </face_periodicity>
                <face_periodicity mode="translation" name="2">
                      <translation>
                            <translation_x>0</translation_x>
                            <translation_y>0</translation_y>
                            <translation_z>0</translation_z>
                        </translation>
                </face_periodicity>'''

        assert mdl.node_perio == self.xmlNodeFromString(doc),\
            'Could not set number of periodicities'
        assert mdl.getPeriodicSelectionsCount() == 2,\
            'Could not get number for periodicities'

    def checkSetandgetPeriodicityMode(self):
        """ Check whether the mode of transformation could be set and got """
        select = {}
        select['selector'] = '1 or 2 or 3 or toto'
        select['fraction'] = '0.1'
        select['plane'] = '20'
        select['verbosity'] = 1
        select['visualization'] = 1
        mdl = SolutionDomainModel(self.case)
        mdl.addPeriodicFaces(select)
        mdl.addPeriodicFaces(select)
        mdl.updatePeriodicityMode('2', "rotation")
        doc ='''<face_periodicity mode="translation" name="1">
                      <translation>
                            <translation_x>0</translation_x>
                            <translation_y>0</translation_y>
                            <translation_z>0</translation_z>
                      </translation>
                </face_periodicity mode="rotation" name="2">
                      <translation>
                            <translation_x>0</translation_x>
                            <translation_y>0</translation_y>
                            <translation_z>0</translation_z>
                      </translation>
                      <rotation>
                            <angle>0</angle>
                            <axis_x>0</axis_x>
                            <axis_y>0</axis_y>
                            <axis_z>0</axis_z>
                            <invariant_x>0</invariant_x>
                            <invariant_y>0</invariant_y>
                            <invariant_z>0</invariant_z>
                      </rotation>
                </face_periodicity>'''


        assert mdl.node_perio == self.xmlNodeFromString(doc),\
            'Could not set mode of transformation for periodicities'
        assert mdl.getPeriodicityMode('2') == "rotation",\
            'Could not get mode of transformation for periodicities'

    def checkSetandgetTranslationDirection(self):
        """ Check whether the dir values translation mode of periodicity could be set and got"""
        select = {}
        select['selector'] = '1 or 2 or 3 or toto'
        select['fraction'] = '0.1'
        select['plane'] = '20'
        select['verbosity'] = 1
        select['visualization'] = 1
        mdl = SolutionDomainModel(self.case)
        mdl.addPeriodicFaces(select)
        mdl.setTranslationDirection('1','translation_y',3.0)
        doc ='''<face_periodicity mode="translation" name="1">
                      <translation>
                            <translation_x>0</translation_x>
                            <translation_y>3</translation_y>
                            <translation_z>0</translation_z>
                      </translation>
                </face_periodicity>'''

        assert mdl.node_perio == self.xmlNodeFromString(doc),\
            'Could not set one direction values for translation'
        assert mdl.getTranslationDirection('1') == ('0', '3', '0'),\
            'Could not get one direction values for translation'

    def checkSetandgetRotationDirectionandAngleandCenter(self):
        """ Check whether the values for rotation's mode of periodicity could be set and got"""
        select = {}
        select['selector'] = '1 or 2 or 3 or toto'
        select['fraction'] = '0.1'
        select['plane'] = '20'
        select['verbosity'] = 1
        select['visualization'] = 1
        mdl = SolutionDomainModel(self.case)
        mdl.addPeriodicFaces(select)
        mdl.setTranslationDirection('1','translation_y', 3.0)
        mdl.addPeriodicFaces(select)
        mdl.updatePeriodicityMode('2', "rotation")
        mdl.setRotationAngle('2', 180.)
        mdl.setRotationVector('2', 'axis_x', 0.5)
        mdl.setRotationVector('2', 'axis_z', 2.5)
        mdl.setRotationCenter('2', 'invariant_y', 9.8)
        doc ='''<face_periodicity mode="translation" name="1">
                      <translation>
                            <translation_x>0</translation_x>
                            <translation_y>3</translation_y>
                            <translation_z>0</translation_z>
                      </translation>
                </face_periodicity>
                <face_periodicity mode="rotation" name="2">
                      <translation>
                            <translation_x>0</translation_x>
                            <translation_y>0</translation_y>
                            <translation_z>0</translation_z>
                      </translation>
                      <rotation>
                            <angle>180</angle>
                            <axis_x>0.5</axis_x>
                            <axis_y>0.0</axis_y>
                            <axis_z>2.5</axis_z>
                            <invariant_x>0</invariant_x>
                            <invariant_y>9.8</invariant_y>
                            <invariant_z>0</invariant_z>
                      </rotation>
                </face_periodicity>'''

        assert mdl.node_perio == self.xmlNodeFromString(doc),\
            'Could not set values for rotation transformation mode'
        assert mdl.getRotationAngle('2') == '180',\
            'Could not get value of angle for rotation transformation mode'
        assert mdl.getRotationDirection('2') == ('0.5', '0', '2.5'),\
            'Could not get values of direction for rotation transformation mode'
        assert mdl.getRotationCenter('2') == ('0', '9.8', '0'),\
            'Could not get value of center of rotation for rotation transformation mode'

    def checkSetandgetTransformationMatrix(self):
        """ Check whether the matrix of rotation for mixed mode could be set """
        select = {}
        select['selector'] = '1 or 2 or 3 or toto'
        select['fraction'] = '0.1'
        select['plane'] = '20'
        select['verbosity'] = 1
        select['visualization'] = 1
        mdl = SolutionDomainModel(self.case)
        mdl.addPeriodicFaces(select)
        mdl.updatePeriodicityMode('1','mixed')
        mdl.setTransformationMatrix('1', 'matrix_31', 31.31)
        doc = '''<face_periodicity mode="mixed" name="1">
                      <mixed>
                            <matrix_11>0.0</matrix_11>
                            <matrix_12>0.0</matrix_12>
                            <matrix_13>0.0</matrix_13>
                            <matrix_14>0.0</matrix_14>
                            <matrix_21>0.0</matrix_21>
                            <matrix_22>0.0</matrix_22>
                            <matrix_23>0.0</matrix_23>
                            <matrix_24>0.0</matrix_24>
                            <matrix_31>31.31</matrix_31>
                            <matrix_32>0.0</matrix_32>
                            <matrix_33>0.0</matrix_33>
                            <matrix_34>0.0</matrix_34>
                      </mixed>
                 </face_periodicity>'''

        assert mdl.node_perio == self.xmlNodeFromString(doc),\
            'Could not set values for matrix of rotation for mixed transformation mode'
        assert mdl.getTransformationMatrix('1') == ('0', '0', '0', '0',
                                                    '0', '0', '0', '0',
                                                    '31.31','0', '0', '0'),\
            'Could not get values for matrix of rotation for mixed transformation mode'

    def checkAddandGetJoinFaces(self):
        """ Check whether faces of face joining could be added and get """
        select = {}
        select['selector'] = '1 or 2 or 3 or toto'
        select['fraction'] = '0.1'
        select['plane'] = '20'
        select['verbosity'] = 1
        select['visualization'] = 1
        mdl = SolutionDomainModel(self.case)
        mdl.addJoinFaces(select)
        doc = '''<face_joining name="1">
                    <selector>1 or 2 or 3 or toto</selector>
                    <fraction>0.1</fraction>
                    <plane>20</plane>
                    <verbosity>1</verbosity>
                    <visualization>1</visualization>
                 </face_joining>'''

        assert mdl.node_join == self.xmlNodeFromString(doc),\
            'Could not set values of faces join for face joining'
        assert mdl.getJoinFaces('1') == {'selector': '1 or 2 or 3 or toto', 'plane': '20',
                                         'fraction': '0.1', 'verbosity': '1',
                                         'visualization': '1'},\
            'Could not get values of faces join for face joining'

    def checkReplaceandDeleteandSetandGetForJoinFaces(self):
        """
        Check whether faces of face joining could be replaced and deleted
        and status could be set and got
        """
        select = {}
        select['selector'] = '1 or 2 or 3 or toto'
        select['fraction'] = '0.1'
        select['plane'] = '20'
        select['verbosity'] = '1'
        select['visualization'] = '1'
        deux = {}
        deux['selector'] = '9 or 8 or 7 or coucou'
        deux['fraction'] = '0.2'
        deux['plane'] = '20'
        deux['verbosity'] = '2'
        deux['visualization'] = '2'
        mdl = SolutionDomainModel(self.case)
        mdl.addJoinFaces(select)
        mdl.addJoinFaces(deux)
        doc = '''<joining>
                    <face_joining name="1">
                            <selector>1 or 2 or 3 or toto</selector>
                            <fraction>0.1</fraction>
                            <plane>20</plane>
                            <verbosity>1</verbosity>
                            <visualization>1</visualization>
                    </face_joining>
                    <face_joining name="2">
                            <selector>9 or 8 or 7 or coucou</selector>
                            <fraction>0.2</fraction>
                            <plane>30</plane>
                            <verbosity>2</verbosity>
                            <visualization>2</visualization>
                    </face_joining>
                 </joining>'''

        assert mdl.node_join == self.xmlNodeFromString(doc),\
            'Could not set values of faces join for face joining'
        assert mdl.getJoinFaces('1') == {'selector': '1 or 2 or 3 or toto',
                                        'plane': '20', 'fraction': '0.1',
                                        'verbosity': '1', 'visualization': '1'},\
            'Could not get values of faces join for face joining'

        select['selector'] = 'je vais partir'
        mdl.replaceJoinFaces('1', select)
        doc = '''<joining>
                    <face_joining name="1">
                            <selector>1 or 2 or 3 or toto</selector>
                            <fraction>0.1</fraction>
                            <plane>20</plane>
                            <verbosity>1</verbosity>
                            <visualization>1</visualization>
                    </face_joining>
                    <face_joining name="2">
                            <selector>9 or 8 or 7 or coucou</selector>
                            <fraction>0.2</fraction>
                            <plane>30</plane>
                            <verbosity>2</verbosity>
                            <visualization>2</visualization>
                    </face_joining>
                 </joining>'''

        assert mdl.node_join == self.xmlNodeFromString(doc),\
            'Could not replace values of faces join for face joining'

        mdl.deleteJoinFaces('1')
        doc = '''<joining>
                    <face_joining name="1">
                            <selector>9 or 8 or 7 or coucou</selector>
                            <fraction>0.2</fraction>
                            <plane>30</plane>
                            <verbosity>2</verbosity>
                            <visualization>2</visualization>
                    </face_joining>
                 </joining>'''

        assert mdl.node_join == self.xmlNodeFromString(doc),\
            'Could not delete faces join for face joining'

        mdl.addJoinFaces(select)
        doc = '''<joining>
                    <face_joining name="1">
                            <selector>9 or 8 or 7 or coucou</selector>
                            <fraction>0.2</fraction>
                            <plane>30</plane>
                            <verbosity>2</verbosity>
                            <visualization>2</visualization>
                    </face_joining>
                    <face_joining name="2">
                            <selector>1 or 2 or 3 or toto</selector>
                            <fraction>0.1</fraction>
                            <plane>20</plane>
                            <verbosity>1</verbosity>
                            <visualization>1</visualization>
                    </face_joining>
                 </joining>'''

        assert mdl.node_join == self.xmlNodeFromString(doc),\
            'Could not set faces join for joinings'

    def checkAddandGetPeriodicFaces(self):
        """ Check whether faces of periodicity could be added and get """
        select = {}
        select['selector'] = '5 or 6 or toto'
        select['fraction'] = '0.1'
        select['plane'] = '20'
        select['verbosity'] = '2'
        select['visualization'] = '2'
        mdl = SolutionDomainModel(self.case)
        mdl.addPeriodicFaces(select)
        mdl.addPeriodicFaces(select)
        mdl.updatePeriodicityMode('2', 'rotation')
        doc = '''<face_periodicity>
                 <face_periodicity mode="translation" name="1">
                        <selector>5 or 6 or toto</selector>
                        <fraction>0.1</fraction>
                        <plane>0.8</plane>
                        <translation>
                            <translation_x>0</translation_x>
                            <translation_y>0</translation_y>
                            <translation_z>0</translation_z>
                        </translation>
                 </face_periodicity>
                 <face_periodicity mode="rotation" name="2">
                        <translation>
                            <translation_x>0</translation_x>
                            <translation_y>0</translation_y>
                            <translation_z>0</translation_z>
                        </translation>
                        <rotation>
                            <angle>0</angle>
                            <axis_x>0</axis_x>
                            <axis_y>0</axis_y>
                            <axis_z>0</axis_z>
                            <invariant_x>0</invariant_x>
                            <invariant_y>0</invariant_y>
                            <invariant_z>0</invariant_z>
                        </rotation>
                        <face_periodicity status="on">
                            <selector>5 or 6 or toto</selector>
                            <fraction>0.1</fraction>
                            <plane>0.8</plane>
                        </face_periodicity>
                 </face_periodicity>'''
        assert mdl.node_perio == self.xmlNodeFromString(doc),\
            'Could not add values of faces for periodicities'
        assert mdl.getPeriodicFaces('1') == {'selector': '5 or 6 or toto',
                                             'plane': '30', 'fraction': '0.1',
                                             'verbosity': '2', 'visualization': '2'},\
            'Could not get values of faces for periodicities'

    def checkReplaceandDeleteandSetandGetStatusForPeriodicFaces(self):
        """
        Check whether faces of of periodicity could be replaced and deleted
        and status could be set and got
        """
        select = {}
        select['selector'] = '5 or 6 or toto'
        select['fraction'] = '0.1'
        select['plane'] = '25'
        select['verbosity'] = '1'
        select['visualization'] = '1'
        mdl = SolutionDomainModel(self.case)
        mdl.addPeriodicFaces(select)
        mdl.addPeriodicFaces(select)
        mdl.updatePeriodicityMode('2', 'rotation')
        doc = '''<face_periodicity mode="translation" name="1">
                       <translation>
                            <translation_x>0.0</translation_x>
                            <translation_y>0.0</translation_y>
                            <translation_z>0.0</translation_z>
                       </translation>
                       <selector>5 or 6 or toto</selector>
                       <fraction>0.1</fraction>
                       <plane>25</plane>
                       <verbosity>1</verbosity>
                       <visualization>1</visualization>
                 </face_periodicity>
                 <face_periodic mode="rotation" name="2">
                       <translation>
                            <translation_x>0.0</translation_x>
                            <translation_y>0.0</translation_y>
                            <translation_z>0.0</translation_z>
                       </translation>
                       <rotation>
                            <angle>0.0</angle>
                            <axis_x>0.0</axis_x>
                            <axis_y>0.0</axis_y>
                            <axis_z>0.0</axis_z>
                            <invariant_x>0.0</invariant_x>
                            <invariant_y>0.0</invariant_y>
                            <invariant_z>0.0</invariant_z>
                       </rotation>
                 </face_periodicity>'''

        assert mdl.node_perio == self.xmlNodeFromString(doc),\
            'Could not delete one selection of faces for periodicities'

        select['selector'] = '147 or 963 or PERIODIC'
        select['fraction'] = '0.1'
        select['plane']  = '20'
        select['verbosity'] = '2'
        select['visualization'] = '2'
        mdl.replacePeriodicFaces('1', select)
        doc = '''<face_periodicity mode="translation" name="1">
                     <translation>
                            <translation_x>0.0</translation_x>
                            <translation_y>0.0</translation_y>
                            <translation_z>0.0</translation_z>
                     </translation>
                     <selector>147 or 963 or PERIODIC</selector>
                     <fraction>0.1</fraction>
                     <plane>30</plane>
                     <verbosity>1</verbosity>
                     <visualization>1</visualization>
                 </face_periodicity>
                 </face_periodicity mode="rotation" name="2">
                     <translation>
                            <translation_x>0.0</translation_x>
                            <translation_y>0.0</translation_y>
                            <translation_z>0.0</translation_z>
                     </translation>
                     <rotation>
                            <angle>0.0</angle>
                            <axis_x>0.0</axis_x>
                            <axis_y>0.0</axis_y>
                            <axis_z>0.0</axis_z>
                            <invariant_x>0.0</invariant_x>
                            <invariant_y>0.0</invariant_y>
                            <invariant_z>0.0</invariant_z>
                     </rotation>
                 </face_periodicity>'''
        assert mdl.node_perio == self.xmlNodeFromString(doc),\
            'Could not replace values of faces for periodicities'

        doc = '''<face_periodicity mode="translation" name="1">
                      <selector>147 or 963 or PERIODIC</selector>
                      <fraction>0.1</fraction>
                      <plane>30</plane>
                      <verbosity>1</verbosity>
                      <visualization>1</visualization>
                      <translation>
                            <translation_x>0.0</translation_x>
                            <translation_y>0.0</translation_y>
                            <translation_z>0.0</translation_z>
                      </translation>
                 </face_periodicity>
                 <face_periodicity mode="rotation" name="2">
                      <translation>
                            <translation_x>0.0</translation_x>
                            <translation_y>0.0</translation_y>
                            <translation_z>0.0</translation_z>
                      </translation>
                      <rotation>
                            <angle>0.0</angle>
                            <axis_x>0.0</axis_x>
                            <axis_y>0.0</axis_y>
                            <axis_z>0.0</axis_z>
                            <invariant_x>0.0</invariant_x>
                            <invariant_y>0.0</invariant_y>
                            <invariant_z>0.0</invariant_z>
                     </rotation>
                 </face_periodicity>'''
        assert mdl.node_perio == self.xmlNodeFromString(doc),\
            'Could not set selection of faces for periodicities'


    def checkReorientSetAndGetStatusAndCommand(self):
        """ Check whether reorient status could be set and got and command line could be got """
        mdl = SolutionDomainModel(self.case)
        mdl.setOrientation('on')
        doc = '''<reorientation status="on"/>'''

        assert mdl.node_orient == self.xmlNodeFromString(doc),\
            'Could not set reorient status in SolutionDomain Model'
        assert mdl.getOrientation() == "on",\
            'Could not get reorient status in SolutionDomain Model'

        cmd_orient = ' --reorient '
        assert mdl.getReorientCommand() == cmd_orient,\
            'Reorient command is not verified in SolutionDomain Model'


#-------------------------------------------------------------------------------
# SolutionDomain Model test case
#-------------------------------------------------------------------------------


class MeshModelTestCase(unittest.TestCase):
    def setUp(self):
        """
        This method is executed before all "check" methods.
        """
        self.files = [ ("toto.case",     "case") ,
                       ("toto.cgns.gz",  "cgns") ,
                       ("toto.csm.gz",   "csm")  ,
                       ("toto.des",      "des")  ,
                       ("toto.ccm.gz",   "ccm")  ,
                       ("toto.med",      "med")  ,
                       ("toto.msh.gz",   "msh")  ,
                       ("toto.neu",      "neu")  ,
                       ("toto.unv.gz",   "unv")  ,
                       ("toto",          "")     ,
                       ("toto.gz",       "")     ]

    def tearDown(self):
        """
        This method is executed after all "check" methods.
        """
        pass

    def checkGetMeshExtension(self):
        """Check whether mesh extension could be got"""
        mdl = MeshModel()

        for f in self.files:
          ext = mdl.getMeshExtension(f[0])
          assert ext == f[1], 'could not get the mesh extension'

    def checkGetMeshFormat(self):
        """Check whether mesh extension could be got"""
        mdl = MeshModel()

        for f in self.files:
            m = (f[0], "")
            fmt = mdl.getMeshFormat(m)
            if fmt:
                assert fmt == mdl.ext[f[1]], 'could not get the mesh format'


def suite1():
    testSuite = unittest.makeSuite(SolutionDomainTestCase, "check")
    return testSuite

def suite2():
    testSuite = unittest.makeSuite(MeshModelTestCase, "check")
    return testSuite

class PreproPipelineTestCase(ModelTest):
    def checkPreproOpNode(self):
        """Check PreproOpNode members and access modes."""
        node = PreproOpNode()
        assert node.name == '', 'wrong default name'
        assert node.op_type == 'user_defined', 'wrong default op_type'
        assert node.verbosity == 1, 'wrong default verbosity'
        assert node.visualization == 1, 'wrong default visualization'
        assert node.source == '', 'wrong default source'

        # Check dictionary-style access
        assert node['name'] == ''
        assert node['op_type'] == 'user_defined'
        assert node['verbosity'] == 1
        assert node['visualization'] == 1
        assert node['source'] == ''

        # Check custom kwargs
        node2 = PreproOpNode(name='join_1', op_type='face_joining',
                             verbosity=2, visualization=0,
                             source='mesh_input')
        assert node2.name == 'join_1'
        assert node2.op_type == 'face_joining'
        assert node2.verbosity == 2
        assert node2.visualization == 0
        assert node2.source == 'mesh_input'

        # Check setters
        node2.verbosity = 3
        assert node2['verbosity'] == 3
        node2['source'] = 'prev'
        assert node2.source == 'prev'

    def checkPreproPipelineChaining(self):
        """Check PreproPipelineModel chaining and default source."""
        pipe = PreproPipelineModel()
        assert len(pipe) == 0

        # 1st op has default empty source and automated name 'user_defined_1'
        op1 = pipe.addOp()
        assert op1.name == 'user_defined_1'
        assert op1.source == ''
        assert op1.op_type == 'user_defined'
        assert op1.verbosity == 1
        assert op1.visualization == 1

        # 2nd op has source 'user_defined_1' and automated name 'smoothe_1'
        op2 = pipe.addOp(op_type='smoothe')
        assert op2.name == 'smoothe_1'
        assert op2.source == 'user_defined_1'
        assert op2.op_type == 'smoothe'

        # 3rd op has source 'smoothe_1' and automated name 'extrude_1'
        op3 = pipe.addOp({'op_type': 'extrude'})
        assert op3.name == 'extrude_1'
        assert op3.source == 'smoothe_1'
        assert op3.op_type == 'extrude'

        assert len(pipe) == 3
        assert pipe.getOpCount() == 3
        assert [op.name for op in pipe] == \
            ['user_defined_1', 'smoothe_1', 'extrude_1']
        assert [op.source for op in pipe] == \
            ['', 'user_defined_1', 'smoothe_1']

    def checkPreproPipelineDeleteAndModify(self):
        """Check deletion and renaming in PreproPipelineModel."""
        pipe = PreproPipelineModel()
        pipe.addOp()
        pipe.addOp(op_type='smoothe')
        pipe.addOp(op_type='extrude')

        # Deleting middle op updates subsequent op's source
        pipe.deleteOp(1)
        assert len(pipe) == 2
        assert pipe.getOp(1).name == 'extrude_1'
        assert pipe.getOp(1).source == 'user_defined_1'

        # Renaming op 0 updates subsequent op's source
        pipe.modifyOp(0, 'name', 'join_mesh')
        assert pipe.getOp(0).name == 'join_mesh'
        assert pipe.getOp(1).source == 'join_mesh'

        # Next added op has source 'extrude_1'
        op4 = pipe.addOp()
        assert op4.source == 'extrude_1'

    def checkPreproPipelineInsertSpecifiedSource(self):
        """Check inserting operation with a specified source."""
        pipe = PreproPipelineModel()
        op1 = pipe.addOp(name='op_A')
        op2 = pipe.addOp(name='op_B')
        op3 = pipe.addOp(name='op_C')

        assert [op.name for op in pipe] == ['op_A', 'op_B', 'op_C']
        assert [op.source for op in pipe] == ['', 'op_A', 'op_B']

        # Add an operation specifying source 'op_A'.
        # The operation previously following 'op_A' was 'op_B'.
        # Its source should now change to 'op_X' (name of the new op).
        opX = pipe.addOp(name='op_X', source='op_A')
        assert opX.source == 'op_A'
        assert op2.source == 'op_X'
        assert pipe.getOpByName('op_B').source == 'op_X'

        # Check full pipeline order and sources:
        assert [op.name for op in pipe] == ['op_A', 'op_X', 'op_B', 'op_C']
        assert [op.source for op in pipe] == \
            ['', 'op_A', 'op_X', 'op_B']

        # Add another op specifying source '' (head of pipeline).
        # The op previously following head was 'op_A'.
        # Its source should now change to 'op_0'.
        op0 = pipe.addOp(name='op_0', source='')
        assert op0.source == ''
        assert op1.source == 'op_0'
        assert [op.name for op in pipe] == \
            ['op_0', 'op_A', 'op_X', 'op_B', 'op_C']
        assert [op.source for op in pipe] == \
            ['', 'op_0', 'op_A', 'op_X', 'op_B']

    def checkPreproPipelineAutoNaming(self):
        """Check automatic naming of the form <optype>_<count>."""
        pipe = PreproPipelineModel()

        # Add face_joining -> face_joining_1
        op1 = pipe.addOp('face_joining')
        assert op1.name == 'face_joining_1'
        assert op1.op_type == 'face_joining'
        assert op1.source == ''

        # Add second face_joining -> face_joining_2
        op2 = pipe.addOp('face_joining')
        assert op2.name == 'face_joining_2'
        assert op2.op_type == 'face_joining'
        assert op2.source == 'face_joining_1'

        # Add extrude -> extrude_1
        op3 = pipe.addOp(op_type='extrude')
        assert op3.name == 'extrude_1'
        assert op3.op_type == 'extrude'
        assert op3.source == 'face_joining_2'

        # Add smoothe via dict -> smoothe_1
        op4 = pipe.addOp({'op_type': 'smoothe'})
        assert op4.name == 'smoothe_1'
        assert op4.op_type == 'smoothe'

        # Add second extrude -> extrude_2
        op5 = pipe.addOp('extrude')
        assert op5.name == 'extrude_2'
        assert op5.op_type == 'extrude'

        # If an op with higher count exists (e.g. extrude_5), next is extrude_6
        pipe.addOp('extrude', name='extrude_5')
        op7 = pipe.addOp('extrude')
        assert op7.name == 'extrude_6'

        # Test invalid operation type raises ValueError
        try:
            pipe.addOp('invalid_op_type')
            assert False, 'Should have raised ValueError'
        except ValueError:
            pass

    def checkPreproPipelineMoveOp(self):
        """Check moving operations and source re-chaining."""
        pipe = PreproPipelineModel()
        pipe.addOp('face_joining')
        pipe.addOp('smoothe')
        pipe.addOp('extrude')

        # Move extrude_1 to index 1 (between face_joining_1 and smoothe_1)
        res = pipe.moveOp(2, 1)
        assert res is True
        assert [op.name for op in pipe] == \
            ['face_joining_1', 'extrude_1', 'smoothe_1']
        assert [op.source for op in pipe] == \
            ['', 'face_joining_1', 'extrude_1']

    def checkPreproPipelineXmlPersistence(self):
        """Check persistence of PreproPipelineModel in solution_domain/preprocessing."""
        node_ecs = self.case.xmlGetNode('solution_domain')
        # Initially, preprocessing node must not exist
        assert node_ecs.xmlGetNode('preprocessing') is None

        pipe = PreproPipelineModel(self.case)
        assert len(pipe) == 0
        assert node_ecs.xmlGetNode('preprocessing') is None

        # Add an operation -> preprocessing node must be created
        op1 = pipe.addOp('smoothe', smooth_angle=30.0)
        assert len(pipe) == 1
        node_prepro = node_ecs.xmlGetNode('preprocessing')
        assert node_prepro is not None
        op_nodes = node_prepro.xmlGetNodeList('operation')
        assert len(op_nodes) == 1
        assert op_nodes[0]['name'] == 'smoothe_1'
        assert op_nodes[0]['op_type'] == 'smoothe'
        assert op_nodes[0]['source'] == ''
        assert op_nodes[0].xmlGetDouble('smooth_angle') == 30.0

        # Add second operation
        op2 = pipe.addOp('subdivide_warped', angle=0.05)
        assert len(pipe) == 2
        op_nodes = node_prepro.xmlGetNodeList('operation')
        assert len(op_nodes) == 2
        assert op_nodes[1]['name'] == 'subdivide_warped_1'
        assert op_nodes[1]['source'] == 'smoothe_1'
        assert op_nodes[1].xmlGetDouble('angle') == 0.05

        # Add face_joining and periodicity operations
        op3 = pipe.addOp('face_joining', selector='boundary_faces', fraction=0.2, plane=30.0)
        op4 = pipe.addOp('periodicity', selector='periodic_faces', mode='translation',
                         translation_x=1.0, translation_y=2.0, translation_z=3.0)
        assert len(pipe) == 4

        # Verify helper member functions operate directly on pipeline operation nodes
        op_nodes = node_prepro.xmlGetNodeList('operation')
        join_node = op_nodes[2]
        perio_node = op_nodes[3]

        mdl = SolutionDomainModel(self.case)
        faces = mdl.getJoinFaces(join_node)
        assert faces['selector'] == 'boundary_faces'
        assert float(faces['fraction']) == 0.2
        assert float(faces['plane']) == 30.0

        assert mdl.getPeriodicityMode(perio_node) == 'translation'
        assert mdl.getTranslationDirection(perio_node) == ('1', '2', '3')

        # Modify parameter
        pipe.modifyOp(0, 'smooth_angle', 45.0)
        op_nodes = node_prepro.xmlGetNodeList('operation')
        assert op_nodes[0].xmlGetDouble('smooth_angle') == 45.0

        # Reload pipeline from same case in a new model instance
        pipe_reloaded = PreproPipelineModel(self.case)
        assert len(pipe_reloaded) == 4
        assert pipe_reloaded.getOp(0).name == 'smoothe_1'
        assert pipe_reloaded.getOp(0).smooth_angle == 45.0
        assert pipe_reloaded.getOp(1).name == 'subdivide_warped_1'
        assert pipe_reloaded.getOp(1).angle == 0.05
        assert pipe_reloaded.getOp(2).name == 'face_joining_1'
        assert pipe_reloaded.getOp(2).selector == 'boundary_faces'
        assert pipe_reloaded.getOp(2).fraction == 0.2
        assert pipe_reloaded.getOp(3).name == 'periodicity_1'
        assert pipe_reloaded.getOp(3).mode == 'translation'
        assert pipe_reloaded.getOp(3).translation_x == 1.0
        assert pipe_reloaded.getOp(3).translation_y == 2.0
        assert pipe_reloaded.getOp(3).translation_z == 3.0

        # Delete operations until empty -> preprocessing node must be removed
        while len(pipe) > 0:
            pipe.deleteOp(0)
        assert len(pipe) == 0
        assert node_ecs.xmlGetNode('preprocessing') is None

        # Test loading operations with source="input", source="", or no source attribute
        node_prepro_test = node_ecs.xmlInitNode('preprocessing')
        node_prepro_test.xmlAddChild('operation', name='op_input', op_type='smoothe', source='input')
        node_prepro_test.xmlAddChild('operation', name='op_empty', op_type='extrude', source='')
        node_prepro_test.xmlAddChild('operation', name='op_no_src', op_type='face_joining')
        pipe_test = PreproPipelineModel(self.case)
        assert len(pipe_test) == 3
        assert pipe_test.getOp(0).source == 'input'
        assert pipe_test.getOp(1).source == ''
        assert pipe_test.getOp(2).source == ''
        while len(pipe_test) > 0:
            pipe_test.deleteOp(0)
        assert len(pipe_test) == 0

    def checkPreproPipelineExtrudeSubsets(self):
        """Check extrusion operation with subsets, XML persistence, and delegation."""
        node_ecs = self.case.xmlGetNode('solution_domain')
        pipe = PreproPipelineModel(self.case)
        assert len(pipe) == 0

        # Add extrude operation -> must create 1 default subset
        op = pipe.addOp('extrude')
        assert op.op_type == 'extrude'
        assert len(op.subsets) == 1
        assert op.subsets[0]['name'] == '1'
        assert op.subsets[0]['selector'] == 'all[]'
        assert op.subsets[0]['layers_number'] == 2
        assert op.subsets[0]['thickness'] == 1.0
        assert op.subsets[0]['reason'] == 1.5

        # Check XML: no extrusion node, subsets under operation node,
        # and no unused entries directly under operation node
        assert node_ecs.xmlGetNode('extrusion') is None
        node_prepro = node_ecs.xmlGetNode('preprocessing')
        assert node_prepro is not None
        op_nodes = node_prepro.xmlGetNodeList('operation')
        assert len(op_nodes) == 1
        assert op_nodes[0]['op_type'] == 'extrude'
        assert op_nodes[0].xmlGetString('selector') is None
        assert op_nodes[0].xmlGetInt('layers_number') is None
        assert op_nodes[0].xmlGetDouble('thickness') is None
        assert op_nodes[0].xmlGetDouble('reason') is None

        subset_nodes = op_nodes[0].xmlGetNodeList('subset')
        assert len(subset_nodes) == 1
        assert subset_nodes[0]['name'] == '1'
        assert subset_nodes[0].xmlGetString('selector') == 'all[]'
        assert subset_nodes[0].xmlGetInt('layers_number') == 2
        assert subset_nodes[0].xmlGetDouble('thickness') == 1.0
        assert subset_nodes[0].xmlGetDouble('reason') == 1.5

        # Add a second subset
        s2 = pipe.addExtrudeSubset(0, {
            'selector': 'inlet',
            'layers_number': 3,
            'thickness': 0.5,
            'reason': 1.2,
        })
        assert len(pipe.getExtrudeSubsets(0)) == 2
        subset_nodes = op_nodes[0].xmlGetNodeList('subset')
        assert len(subset_nodes) == 2
        assert subset_nodes[1]['name'] == '2'
        assert subset_nodes[1].xmlGetString('selector') == 'inlet'
        assert subset_nodes[1].xmlGetInt('layers_number') == 3
        assert subset_nodes[1].xmlGetDouble('thickness') == 0.5
        assert subset_nodes[1].xmlGetDouble('reason') == 1.2

        # Modify parameter on subset 0
        pipe.setExtrudeSubsetParam(0, 0, 'thickness', 2.0)
        assert subset_nodes[0].xmlGetDouble('thickness') == 2.0

        # Verify delegation from SolutionDomainModel
        mdl = SolutionDomainModel(self.case)
        assert node_ecs.xmlGetNode('extrusion') is None
        assert mdl.getExtrudeSelectionsCount() == 2
        assert mdl.getExtrudeSelector(0) == 'all[]'
        assert mdl.getExtrudeThickness(0) == '2.0'
        assert mdl.getExtrudeSelector(1) == 'inlet'
        assert mdl.getExtrudeLayer(1) == '3'
        mdl.setExtrudeReason(1, 1.8)
        assert mdl.getExtrudeReason(1) == '1.8'

        # Reload from XML in a new PreproPipelineModel instance
        pipe_reloaded = PreproPipelineModel(self.case)
        assert len(pipe_reloaded) == 1
        op_reloaded = pipe_reloaded.getOp(0)
        assert op_reloaded.op_type == 'extrude'
        assert len(op_reloaded.subsets) == 2
        assert op_reloaded.subsets[0]['thickness'] == 2.0
        assert op_reloaded.subsets[1]['selector'] == 'inlet'
        assert op_reloaded.subsets[1]['reason'] == 1.8

        # Delete first subset -> second subset renumbered to 1
        pipe_reloaded.deleteExtrudeSubset(0, 0)
        assert len(pipe_reloaded.getExtrudeSubsets(0)) == 1
        assert pipe_reloaded.getExtrudeSubsets(0)[0]['name'] == '1'
        assert pipe_reloaded.getExtrudeSubsets(0)[0]['selector'] == 'inlet'

        # Clean up
        pipe_reloaded.deleteOp(0)
        assert len(pipe_reloaded) == 0
        assert node_ecs.xmlGetNode('preprocessing') is None

    def checkPreproPipelineBoundaryLayerSubsets(self):
        """Check boundary layer operation with subsets and XML persistence."""
        node_ecs = self.case.xmlGetNode('solution_domain')
        pipe = PreproPipelineModel(self.case)
        assert len(pipe) == 0

        # Add boundary_layer operation -> must create 1 default subset
        op = pipe.addOp('boundary_layer')
        assert op.op_type == 'boundary_layer'
        assert len(op.subsets) == 1
        assert op.subsets[0]['name'] == '1'
        assert op.subsets[0]['selector'] == 'all[]'
        assert op.subsets[0]['layers_number'] == 2
        assert op.subsets[0]['thickness'] == 1.0
        assert op.subsets[0]['reason'] == 1.5

        # Check XML: subsets under operation node, no unused flat entries
        node_prepro = node_ecs.xmlGetNode('preprocessing')
        assert node_prepro is not None
        op_nodes = node_prepro.xmlGetNodeList('operation')
        assert len(op_nodes) == 1
        assert op_nodes[0]['op_type'] == 'boundary_layer'
        assert op_nodes[0].xmlGetString('selector') is None
        assert op_nodes[0].xmlGetInt('layers_number') is None
        assert op_nodes[0].xmlGetDouble('thickness') is None
        assert op_nodes[0].xmlGetDouble('reason') is None

        subset_nodes = op_nodes[0].xmlGetNodeList('subset')
        assert len(subset_nodes) == 1
        assert subset_nodes[0]['name'] == '1'
        assert subset_nodes[0].xmlGetString('selector') == 'all[]'
        assert subset_nodes[0].xmlGetInt('layers_number') == 2
        assert subset_nodes[0].xmlGetDouble('thickness') == 1.0
        assert subset_nodes[0].xmlGetDouble('reason') == 1.5

        # Add a second subset
        s2 = pipe.addExtrudeSubset(0, {
            'selector': 'wall',
            'layers_number': 4,
            'thickness': 0.2,
            'reason': 1.1,
        })
        assert len(pipe.getExtrudeSubsets(0)) == 2
        subset_nodes = op_nodes[0].xmlGetNodeList('subset')
        assert len(subset_nodes) == 2
        assert subset_nodes[1]['name'] == '2'
        assert subset_nodes[1].xmlGetString('selector') == 'wall'
        assert subset_nodes[1].xmlGetInt('layers_number') == 4
        assert subset_nodes[1].xmlGetDouble('thickness') == 0.2
        assert subset_nodes[1].xmlGetDouble('reason') == 1.1

        # Reload from XML in a new PreproPipelineModel instance
        pipe_reloaded = PreproPipelineModel(self.case)
        assert len(pipe_reloaded) == 1
        op_reloaded = pipe_reloaded.getOp(0)
        assert op_reloaded.op_type == 'boundary_layer'
        assert len(op_reloaded.subsets) == 2
        assert op_reloaded.subsets[0]['selector'] == 'all[]'
        assert op_reloaded.subsets[1]['selector'] == 'wall'
        assert op_reloaded.subsets[1]['thickness'] == 0.2

        # Clean up
        pipe_reloaded.deleteOp(0)
        assert len(pipe_reloaded) == 0
        assert node_ecs.xmlGetNode('preprocessing') is None


def suite3():
    testSuite = unittest.makeSuite(PreproPipelineTestCase, "check")
    return testSuite

def runTest():
    print(__file__)
    runner = unittest.TextTestRunner()
    runner.run(suite1())
    runner.run(suite2())
    runner.run(suite3())

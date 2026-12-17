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
Progress and state of a run read from the files written by the solver in its
execution directory, independent of Qt:

- setup.log: time step type, reference time step, start and stop criteria
  (see cs_time_step_log_setup); setup.xml when there is no setup.log yet;
- run_solver.log, read incrementally: code_saturne version, number of cells,
  current time step and time ("INSTANT ... TIME STEP NUMBER" lines), changes
  of the stop criteria through the control_file, end of the calculation,
  and warnings printed with cs_base_warn or as "@ @@ WARNING" banners;
- warnings.log: warnings printed with cs_log_warning, between separator
  lines, or written directly to the warnings log, as paragraphs (the file
  is only created by the first one).

Time steps are only logged at the listing frequency, so the current step may
lag behind the time plot files.
"""

#-------------------------------------------------------------------------------
# Library modules import
#-------------------------------------------------------------------------------


import numpy as np
import os
import re

from code_saturne.gui.trackcvg.TimePlotReader import read_error

#-------------------------------------------------------------------------------
# Constants
#-------------------------------------------------------------------------------

STEADY, CONSTANT, ADAPTIVE, LOCAL = "steady", "constant", "adaptive", "local"

# idtvar names in setup.log, time_passing values in setup.xml
_DT_TYPES = {"CS_TIME_STEP_STEADY": STEADY, "CS_TIME_STEP_CONSTANT": CONSTANT,
             "CS_TIME_STEP_ADAPTIVE": ADAPTIVE, "CS_TIME_STEP_LOCAL": LOCAL,
             "-1": STEADY, "0": CONSTANT, "1": ADAPTIVE, "2": LOCAL}

_NUM = r"[-+0-9.eE]+"

# setup.log
_SETUP_RE = {
    "dt_type": re.compile(r"^\s*idtvar:\s+(\S+)", re.M),
    "dt_ref": re.compile(r"^\s*dtref:\s+(%s)" % _NUM, re.M),
    "nt_prev": re.compile(r"^\s*nt_prev:\s+(\d+)", re.M),
    "t_prev": re.compile(r"^\s*t_prev:\s+(%s)" % _NUM, re.M),
    "nt_max": re.compile(r"^\s*nt_max:\s+(-?\d+)", re.M),
    "t_max": re.compile(r"^\s*t_max:\s+(%s)" % _NUM, re.M),
}

# run_solver.log
_VERSION_RE = re.compile(r"^\s+Version\s+(\S+)\s*$", re.M)
# final mesh summary (cs_mesh_print_info), in serial and parallel
_CELLS_RE = re.compile(r"^ Mesh\n\s+Number of cells:\s+(\d+)", re.M)
_STEP_RE = re.compile(r"^ INSTANT\s+(%s)\s+TIME STEP NUMBER\s+(\d+)" % _NUM, re.M)
_STEP_NCFD_RE = re.compile(r"^   \*\* Physical time:\s+(%s)\s+s\s+Iteration:\s+(\d+)" % _NUM, re.M)
# log tables written at each listing step (cs_log_iteration.cpp): the
# variables solved ("c" lines of the convergence table) and the minimum and
# maximum of the fields on the cells ("v" lines)
_CONV_RE = re.compile(r"^c  (\S+(?: \S+)*?)\s+[-+]?\d[\d.eE+-]*\s+\d+\s", re.M)
_FIELDS_HEAD = "  ** Field values on cells\n"
_END_RE = re.compile(r"^\s+END OF CALCULATION\s*$", re.M)
_CTRL_NT_RE = re.compile(r"^\s+max_time_step\s+(\d+) \(", re.M)
# echo of "postprocess_time_step N [writer]": outputs added at step N
_CTRL_POST_RE = re.compile(r"^\s+postprocess_time_step\s+(\d+)\s+-?\d+\s*$", re.M)
_CTRL_T_RE = re.compile(r"^\s+max_time_value\s+(%s) \(" % _NUM, re.M)
# cs_base_warn: "code_saturne: file:line: Warning", message on next lines;
# banners: "@ @@ WARNING: title"
_WARN_RE = re.compile(r"^code_saturne: \S+:\d+: Warning\n"
                      r"|^@ @@ WARNING:?\s*(.*)$", re.M)

# warnings.log: each message between two separator lines
_SEPARATOR_RE = re.compile(r"^-{80}\n", re.M)

#-------------------------------------------------------------------------------
# Utility function
#-------------------------------------------------------------------------------

def get_solver_name(fname = ""):
    """
    Retrieve solver name from first lines of log file
    """
    retval = "unknown"
    if fname:
        with open(fname, "r") as f:
            lines = [line for _, line in zip(range(2), f)]

        if len(lines) == 2:
            if "cs_solver" in lines[1]:
                retval = "code_saturne"
            elif "nc_solver" in lines[1]:
                retval = "neptune_cfd"
    return retval

#-------------------------------------------------------------------------------
# Incremental reading of a growing text file
#-------------------------------------------------------------------------------

class _TextTail(object):
    """
    Text appended to a file since the previous read, complete lines only.
    """

    def __init__(self, path):
        self.path = path
        self.mtime = None
        self._reset()


    def _reset(self):
        self._offset = 0
        self._identity = None
        self._pending = b""


    def read(self):
        """
        Return (text, restarted): the complete lines appended since the
        previous call, and whether the file was replaced or truncated (the
        text then starts from the beginning of the file).
        """
        try:
            st = os.stat(self.path)
        except OSError:
            return "", False
        restarted = False
        identity = (st.st_dev, st.st_ino)
        if self._identity is not None \
           and (identity != self._identity or st.st_size < self._offset):
            self._reset()
            restarted = True
        self._identity = identity
        self.mtime = st.st_mtime
        if st.st_size == self._offset:
            return "", restarted
        with open(self.path, "rb") as f:
            f.seek(self._offset)
            chunk = f.read(st.st_size - self._offset)
        self._offset += len(chunk)
        buf = self._pending + chunk
        end = buf.rfind(b"\n")
        if end < 0:
            self._pending = buf
            return "", restarted
        self._pending = buf[end + 1:]
        # "\r\n" line ends of logs written on Windows read as "\n", as text
        # files opened with open()
        text = buf[:end + 1].decode("utf-8", errors="replace").replace("\r\n", "\n")
        return text, restarted

#-------------------------------------------------------------------------------
# Run information
#-------------------------------------------------------------------------------

def _first_line(text):
    """First non-empty line of a message, without banner characters."""
    for line in text.split("\n"):
        line = _BANNER_RE.sub("", line).strip()
        if line:
            return line
    return ""

_BANNER_RE = re.compile(r"^[@\s]*(WARNING:?)?")

_HEADER_RE = re.compile(r"^code_saturne: \S+:\d+: Warning$")


def _header_title(rest):
    """
    Title of a warning from the lines following a cs_base_warn header.
    The message is printed just after the header, or after one or two
    blank lines, then starting at the first column; banner lines ("@") are
    skipped. Otherwise (another header, or log output, indented, after a
    blank line), the message went to warnings.log: return None. Return ""
    if the following lines are not written yet.
    """
    lines = rest.split("\n")
    blanks = 0
    for i, line in enumerate(lines):
        if i == len(lines) - 1:
            return ""                         # end of the text read so far
        s = line.strip()
        if not s:
            blanks += 1
            if blanks > 2:
                return None
            continue
        if not s.strip("@"):
            continue                          # banner line
        if _HEADER_RE.match(s) or (blanks and line[0] in " \t"):
            return None
        return _BANNER_RE.sub("", s).strip() or None
    return ""


class FieldExtremaPlot(object):
    """
    Minimum and maximum of the variables solved at each listing step of
    run_solver.log, with the interface of a time plot file
    (TimePlotReader.TimePlotFile): one column per variable, against the
    physical time; "values" are the maxima, "minima" and "maxima" give
    both. Filled by RunInfo.
    """

    def __init__(self, run_dir):
        self.path = os.path.join(run_dir, "field_extrema")
        self.format = "log"
        self.coords = None
        self.n_rejected = 0
        self.last_rejected = None
        self.n_restarts = 0
        self.reset()


    def reset(self):
        if getattr(self, "_t", None):
            self.n_restarts += 1
        self.x_kind = "time"
        self.names = []
        self._keys = []
        self._t = []
        self._steps = []
        self._rows = []
        self._cache = None


    def add(self, t, step, keys, rows):
        # the curves are those of the first table (the variables solved do
        # not change along a run)
        if not self._keys:
            self._keys = list(keys)
            self.names = list(keys)
        nan = (float("nan"), float("nan"))
        self._t.append(t)
        self._steps.append(step)
        self._rows.append([rows.get(k, nan) for k in self._keys])
        self._cache = None


    def update(self):
        return 0          # read with run_solver.log by RunInfo.update


    @property
    def n_rows(self):
        return len(self._t)


    def _arrays(self):
        if self._cache is None:
            v = np.array(self._rows, dtype=float).reshape(len(self._t), len(self.names), 2)
            self._cache = (np.array(self._t, dtype=float), v[:, :, 0], v[:, :, 1])
        return self._cache


    @property
    def x(self):
        return self._arrays()[0]


    @property
    def minima(self):
        return self._arrays()[1]


    @property
    def maxima(self):
        return self._arrays()[2]


    @property
    def values(self):
        return self.maxima


    @property
    def steps(self):
        return np.array(self._steps, dtype=float)


    def column(self, name):
        return self.values[:, self.names.index(name)]


    @property
    def x_label(self):
        return "Time (s)"


class RunInfo(object):
    """
    Progress and state of a run, from the files of its execution directory.
    Call update() periodically; attributes are None while unknown.
    """

    def __init__(self, run_dir):
        from code_saturne.base.cs_package import package
        self.run_dir = run_dir
        self._log = _TextTail(os.path.join(run_dir, "run_solver.log"))
        self._solver_name = get_solver_name(os.path.join(run_dir, "run_solver.log"))
        self._pkg = package(name=self._solver_name)
        # min and max of the fields along the run, plotted as a time plot file
        self.field_plot = FieldExtremaPlot(run_dir)
        self._warn_stat = None
        self._clear_setup()
        self._clear_log()
        self.file_warnings = []      # [title, count] from warnings.log
        self.errors = {}             # file name: reason of the last read failure


    def _clear_setup(self):
        self.dt_type = None
        self.dt_ref = None
        self.nt_prev = None
        self.t_prev = None
        self._nt_max_setup = None
        self._t_max_setup = None
        self._nt_add = None          # setup.xml "_add" criteria, relative to
        self._t_add = None           # the restart step or time
        self._setup_done = False


    def _clear_log(self):
        self.version = None
        self.n_cells = None
        self.nt_first = None         # first step logged by this run
        self.t_first = None
        self.nt_cur = None
        self.t_cur = None
        self.dt_cur = None
        self.ended = False           # "END OF CALCULATION" logged
        self._ctrl = None            # stop criterion of the control_file,
                                     # ("nt", n) or ("t", t)
        self.post_step = None        # last output step asked in the control_file
        self._carry = ""
        self.log_warnings = []       # [title, count] from run_solver.log
        self.solved = []             # variables solved, in the log order
        self.field_range = {}        # field name: (minimum, maximum)
        self.field_step = None       # step of these values
        self.field_plot.reset()
        self._fcarry = ""


    # Stop criteria: the last control_file change replaces the criteria of
    # the setup (cs_time_step_define_nt_max cancels t_max and the reverse)

    @property
    def nt_max(self):
        if self._ctrl is not None:
            return self._ctrl[1] if self._ctrl[0] == "nt" else None
        if self._nt_max_setup is not None:
            return self._nt_max_setup
        if self._nt_add is not None and self._start_step() is not None:
            return self._start_step() + self._nt_add
        return None


    @property
    def t_max(self):
        if self._ctrl is not None:
            return self._ctrl[1] if self._ctrl[0] == "t" else None
        if self._t_max_setup is not None:
            return self._t_max_setup
        if self._t_add is not None and self._start_time() is not None:
            return self._start_time() + self._t_add
        return None


    def _start_step(self):
        if self.nt_prev is not None:
            return self.nt_prev
        if self.nt_first is not None:
            return self.nt_first - 1
        return None


    def _start_time(self):
        if self.t_prev is not None:
            return self.t_prev
        if self.t_first is not None and self.dt_ref is not None:
            return self.t_first - self.dt_ref
        return None


    @property
    def progress(self):
        """
        Fraction of this run done (from its start step or time to its stop
        criterion), or None.
        """
        if self.t_max is not None and self.t_cur is not None:
            t0 = self._start_time() or 0.0
            if self.t_max > t0:
                return min(1.0, max(0.0, (self.t_cur - t0) / (self.t_max - t0)))
        if self.nt_max is not None and self.nt_cur is not None:
            n0 = self._start_step() or 0
            if self.nt_max > n0:
                return min(1.0, max(0.0, (self.nt_cur - n0) / (self.nt_max - n0)))
        return None


    @property
    def warnings(self):
        """[title, count] of warnings.log, then of run_solver.log."""
        return self.file_warnings + self.log_warnings


    @property
    def n_warnings(self):
        return sum(c for t, c in self.warnings)


    @property
    def log_mtime(self):
        """Last change of run_solver.log (seconds since the epoch), or None."""
        return self._log.mtime


    # Reading

    def update(self):
        """
        Read what changed since the previous call. Return True if something
        changed. A file that cannot be read is left out, the reason is in
        "errors" ({file name: reason}), and it is read again next time.
        """
        changed = False
        steps = []
        if not self._setup_done:
            steps.append(("setup.log", self._read_setup))
        steps += [("run_solver.log", self._read_log), ("warnings.log", self._read_warnings)]
        for name, read in steps:
            try:
                changed |= bool(read())
                self.errors.pop(name, None)
            except Exception as e:
                self.errors[name] = read_error(e)
        return changed


    def _read_setup(self):
        before = (self.dt_type, self.dt_ref, self.nt_prev, self.t_prev,
                  self._nt_max_setup, self._t_max_setup, self._nt_add, self._t_add)
        path = os.path.join(self.run_dir, "setup.log")
        try:
            with open(path, errors="replace") as f:
                text = f.read()
        except OSError:
            text = None
        if text is not None:
            found = {k: r.search(text) for k, r in _SETUP_RE.items()}
            if found["dt_type"]:
                self.dt_type = _DT_TYPES.get(found["dt_type"].group(1))
            if found["dt_ref"]:
                self.dt_ref = float(found["dt_ref"].group(1))
            if found["nt_prev"]:
                self.nt_prev = int(found["nt_prev"].group(1))
            if found["t_prev"]:
                self.t_prev = float(found["t_prev"].group(1))
            if found["t_max"]:
                self._t_max_setup = float(found["t_max"].group(1))
                self._nt_max_setup = None
                self._setup_done = True
            elif found["nt_max"]:
                self._nt_max_setup = int(found["nt_max"].group(1))
                self._setup_done = True
        if not self._setup_done:
            self._read_setup_xml()
        after = (self.dt_type, self.dt_ref, self.nt_prev, self.t_prev,
                 self._nt_max_setup, self._t_max_setup, self._nt_add, self._t_add)
        return after != before


    def _read_setup_xml(self):
        """Values from setup.xml, until setup.log is written."""
        from code_saturne.model.XMLengine import Case
        if self._solver_name == 'code_saturne':
            from code_saturne.model.TimeStepModel import TimeStepModel
        elif self._solver_name == 'neptune_cfd':
            from code_saturne.model.TimeStepModelNeptune import TimeStepModel

        tsm = TimeStepModel(Case(package=self._pkg,
                                 file_name=os.path.join(self.run_dir, "setup.xml")))

        self._t_max_setup = self._t_add = self._nt_max_setup = self._nt_add = None
        if self._solver_name == 'code_saturne':
            tp = int(tsm.getTimePassing())
            self.dt_type = _DT_TYPES.get(str(tp))

            crit_type, crit_val = tsm.getStopCriterion()
            if crit_type == 'iterations':
                self._nt_max_setup = int(crit_val)
            elif crit_type == 'iterations_add':
                self._nt_add = int(crit_val)
            elif crit_type == 'maximum_time':
                self._t_max_setup = float(crit_val)
            elif crit_type == 'maximum_time_add':
                self._t_add = float(crit_val)

        elif self._solver_name == "neptune_cfd":
            # NCFD uses a string based code
            self.dt_type = tsm.getTimePassingChoice()
            crit_type = tsm.getTimeStopChoice()
            if crit_type == 'iteration':
                self._nt_max_setup = int(tsm.getTimeStepsNumber())
            elif crit_type == 'time':
                self._t_max_setup = float(tsm.getMaximumTime())

        self.dt_ref = float(tsm.getTimeStep())


    def _read_log(self):
        text, restarted = self._log.read()
        if restarted:
            self._clear_log()
        if not text:
            return restarted
        self._read_log_fields(text, (self.t_cur, self.nt_cur))
        text = self._carry + text
        self._carry = ""

        if self.version is None:
            m = _VERSION_RE.search(text)
            if m:
                self.version = m.group(1)
        if self.n_cells is None:
            m = _CELLS_RE.search(text)
            if m:
                self.n_cells = int(m.group(1))

        _STEP_SEARCH = None
        if self._solver_name == "code_saturne":
            _STEP_SEARCH = _STEP_RE
        elif self._solver_name == "neptune_cfd":
            _STEP_SEARCH = _STEP_NCFD_RE
        steps = _STEP_SEARCH.findall(text[-4096:]) if self.nt_first is not None else []
        if not steps:
            steps = _STEP_SEARCH.findall(text)
        if steps:
            if self.nt_first is None:
                self.t_first, self.nt_first = float(steps[0][0]), int(steps[0][1])
            prev = (self.t_cur, self.nt_cur)
            t, n = float(steps[-1][0]), int(steps[-1][1])
            if len(steps) > 1:
                prev = (float(steps[-2][0]), int(steps[-2][1]))
            if prev[0] is not None and n > prev[1]:
                self.dt_cur = (t - prev[0]) / (n - prev[1])
            self.t_cur, self.nt_cur = t, n

        if not self.ended and _END_RE.search(text):
            self.ended = True

        ctrl = [(m.start(), "nt", int(m.group(1))) for m in _CTRL_NT_RE.finditer(text)] \
            + [(m.start(), "t", float(m.group(1))) for m in _CTRL_T_RE.finditer(text)]
        if ctrl:
            self._ctrl = max(ctrl)[1:]           # the last one in the log
        post = _CTRL_POST_RE.findall(text)
        if post:
            self.post_step = int(post[-1])

        self._read_log_warnings(text)
        return True


    def _read_log_fields(self, raw, step_before):
        """
        Minimum and maximum of the fields at each listing step. A table not
        complete yet is read again with the next lines of the log.
        """
        text = self._fcarry + raw
        self._fcarry = ""
        for m in _CONV_RE.finditer(text):
            if m.group(1) not in self.solved:
                self.solved.append(m.group(1))
        if self._solver_name == "code_saturne":
            steps = [(m.start(), float(m.group(1)), int(m.group(2)))
                     for m in _STEP_RE.finditer(text)]
        elif self._solver_name == "neptune_cfd":
            steps = [(m.start(), float(m.group(1)), int(m.group(2)))
                     for m in _STEP_NCFD_RE.finditer(text)]
            # Update solved with velocites/enthalpies if needed
            if "velocities" in self.solved or "enthalpies" in self.solved:
                needs_enthalpy = False
                if "enthalpies" in self.solved:
                    needs_enthalpy = True
                fld_names = []
                for n in self.solved:
                    if "vol_f_" in  n:
                        fld_names.append(n.split("vol_f_")[1])
                for fld in fld_names:
                    self.solved.append("_".join(["U", fld]))
                    if needs_enthalpy:
                        self.solved.append("_".join(["enthalpy", fld]))

        i_step = 0
        # (time, step) of the table; values written before the first step
        # are the initial state, not plotted
        t, step = step_before if step_before[1] is not None \
            else (None, self.nt_prev or 0)
        start = text.find(_FIELDS_HEAD)
        while start >= 0:
            table = self._field_table(text, start)
            if table is None:
                self._fcarry = text[start:]
                break
            rows, end = table
            while i_step < len(steps) and steps[i_step][0] < start:
                t, step = steps[i_step][1:]
                i_step += 1
            self.field_step = step
            self.field_range = rows
            if t is not None:
                keys = self._shown_keys(rows)
                if keys:
                    self.field_plot.add(t, step, keys, rows)
            start = text.find(_FIELDS_HEAD, end)


    @staticmethod
    def _field_table(text, start):
        """
        Rows of the field table at start and the position after it, or None
        if its end is not written yet.
        """
        rows = {}
        pos = text.find("\n", start) + 1
        while pos > 0:
            eol = text.find("\n", pos)
            if eol < 0:
                return None                # the last line is not complete
            line = text[pos:eol]
            if line.startswith("v "):
                words = line[1:].split()
                try:
                    rows[" ".join(words[:-4])] = (float(words[-4]), float(words[-3]))
                except (IndexError, ValueError):
                    pass
            elif rows and not line.strip():
                return rows, eol
            pos = eol + 1
        return None


    def _shown_keys(self, rows):
        """
        Keys of the variables solved (the norm of a vector), then of the
        Courant number when the setup logs it.
        """
        out = []
        # the wall distance is solved once, before the time loop
        for name in [n for n in self.solved if n != "Wall distance"] + ["CourantNb"]:
            for key in ("\u01c1%s\u01c1" % name, name):
                if key in rows:
                    out.append(key)
                    break
        return out


    @property
    def field_extrema(self):
        """
        [(name, minimum, maximum)] at the last listing step.
        """
        return [(k,) + self.field_range[k] for k in self._shown_keys(self.field_range)]


    def _read_log_warnings(self, text):
        counts = dict((t, i) for i, (t, c) in enumerate(self.log_warnings))
        skip_banner_until = -1
        for m in _WARN_RE.finditer(text):
            if m.group(0).startswith("code_saturne:"):
                rest = text[m.end():m.end() + 2048]
                title = _header_title(rest)
                if title == "":
                    # message not written yet: read again with the next lines
                    self._carry = text[m.start():]
                    break
                if title is None:
                    continue          # message in warnings.log, counted there
                # a banner just after the header is the same warning
                skip_banner_until = m.end() + rest.find(title) + len(title)
            else:
                if m.start() <= skip_banner_until:
                    continue
                title = m.group(1).strip() or "Warning"
            if title in counts:
                self.log_warnings[counts[title]][1] += 1
            else:
                counts[title] = len(self.log_warnings)
                self.log_warnings.append([title, 1])


    def _read_warnings(self):
        path = os.path.join(self.run_dir, "warnings.log")
        try:
            st = os.stat(path)
        except OSError:
            if self.file_warnings:
                self.file_warnings = []
                self._warn_stat = None
                return True
            return False
        stat = (st.st_ino, st.st_size, st.st_mtime)
        if stat == self._warn_stat:
            return False
        self._warn_stat = stat
        with open(path, errors="replace") as f:
            text = f.read()
        # cs_log_warning: separator, message, separator (messages at odd
        # positions, the last one only once its closing separator is
        # written); messages written directly: paragraphs between them, once
        # followed by a blank line or a separator
        parts = _SEPARATOR_RE.split(text)
        titles = []
        for i, part in enumerate(parts):
            last = i == len(parts) - 1
            if i % 2 == 1:
                if not last:
                    titles.append(_first_line(part) or "Warning")
                continue
            paragraphs = re.split(r"\n[ \t]*\n", part)
            for j, para in enumerate(paragraphs):
                if para.strip() and (j < len(paragraphs) - 1 or not last):
                    titles.append(_first_line(para))
        warnings, index = [], {}
        for title in titles:
            if title in index:
                warnings[index[title]][1] += 1
            else:
                index[title] = len(warnings)
                warnings.append([title, 1])
        changed = warnings != self.file_warnings
        self.file_warnings = warnings
        return changed

#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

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
Incremental readers for the time plot files written by the solver
(see src/base/cs_time_plot.cpp), independent of Qt:

- TimePlotFile reads one CSV or DAT file, keeping its position so that each
  update only parses the lines appended since the previous one;
- RunTimePlots finds the time plot files of a run directory (residuals and
  monitoring probes) and updates them together.
"""

#-------------------------------------------------------------------------------
# Library modules import
#-------------------------------------------------------------------------------

import os
import re
import warnings

import numpy as np

#-------------------------------------------------------------------------------
# Constants
#-------------------------------------------------------------------------------

ITERATION = "iteration"
TIME = "time"

# "name [x; y; z]" in CSV headers, "name [x, y, z]" in DAT headers
_COORDS_RE = re.compile(r"^(.*?)\s*\[([^\]]*)\]\s*$")

#-------------------------------------------------------------------------------
# Header parsing helpers
#-------------------------------------------------------------------------------

def _split_name_coords(title):
    """
    Split a column title into its name and coordinates (or None).
    """
    title = title.strip()
    m = _COORDS_RE.match(title)
    if m:
        try:
            xyz = [float(v) for v in re.split(r"[;,]", m.group(2))]
            if len(xyz) == 3:
                return m.group(1).strip(), xyz
        except ValueError:
            pass
    return title, None


def read_error(e):
    """Short reason of a read error, for the messages."""
    if isinstance(e, OSError) and e.strerror:
        return e.strerror
    return "%s: %s" % (type(e).__name__, e) if str(e) else type(e).__name__


def _x_kind(token):
    """
    Abscissa type from the first column title.
    """
    token = " ".join(token.strip().lower().replace("_", " ").split())
    if token in ("iteration", "iterations", "iter", "nt", "niter",
                 "time step", "time steps", "time step number"):
        return ITERATION
    return TIME

#-------------------------------------------------------------------------------
# Single time plot file
#-------------------------------------------------------------------------------

class TimePlotFile(object):
    """
    Incremental reader for one time plot file (CSV or DAT format).

    The first column is the abscissa (time step number or physical time),
    the other ones are the plotted values (probes, residuals...).
    Only complete lines are read: a line still being written by the solver is
    kept for the next update. Lines whose number of values does not match the
    header are skipped and counted, so that they cannot shift the following
    ones.
    """

    def __init__(self, path):
        self.path = path
        self.format = "dat" if path.endswith(".dat") else "csv"
        self.n_restarts = 0
        self.error = None                # reason of the last read failure
        self._reset()


    def _reset(self):
        self._offset = 0
        self._pending = b""
        self._identity = None
        self._header_done = False
        self._dat_columns_kind = None
        self._dat_legend = None          # legend line without "#" (older files)
        self.x_kind = None
        self.names = []
        self.coords = None
        self.n_rejected = 0
        self.last_rejected = None
        self._line_no = 0
        self._n = 0
        self._data = np.empty((0, 0))


    # Data access

    @property
    def n_rows(self):
        return self._n


    @property
    def x(self):
        """
        Abscissa values (time step numbers or physical times).
        """
        return self._data[:self._n, 0]


    @property
    def values(self):
        """
        Values, one column per curve.
        """
        return self._data[:self._n, 1:]


    def column(self, name):
        """
        Values of the curve with the given name.
        """
        return self._data[:self._n, 1 + self.names.index(name)]


    @property
    def x_label(self):
        if self.x_kind == ITERATION:
            return "Iteration"
        return "Time (s)"


    # Reading

    def update(self):
        """
        Read the lines appended since the previous call.
        Return the number of new rows.
        """
        try:
            st = os.stat(self.path)
        except OSError:
            return 0

        identity = (st.st_dev, st.st_ino)
        if self._identity is not None \
           and (identity != self._identity or st.st_size < self._offset):
            # file replaced or rewritten from the start (restarted run)
            n_restarts = self.n_restarts + 1
            self._reset()
            self.n_restarts = n_restarts
        self._identity = identity

        if st.st_size == self._offset:
            return 0

        with open(self.path, "rb") as f:
            f.seek(self._offset)
            chunk = f.read(st.st_size - self._offset)
        self._offset += len(chunk)

        buf = self._pending + chunk
        end = buf.rfind(b"\n")
        if end < 0:
            self._pending = buf
            return 0
        self._pending = buf[end + 1:]
        lines = buf[:end].decode("utf-8", errors="replace").split("\n")

        return self._consume(lines)


    def _consume(self, lines):
        first = self._line_no + 1        # file line number of lines[0]
        self._line_no += len(lines)

        # header
        i = 0
        while not self._header_done and i < len(lines):
            s = lines[i].strip()
            if s and self._read_header_line(s):
                i += 1
            elif not s:
                i += 1
            # else: first data line, header now complete

        n_cols = len(self.names) + 1
        if self.format == "csv":
            # one comma less than columns; blank and comment lines are ignored
            sel, numbers = [], []
            for k in range(i, len(lines)):
                line = lines[k]
                if line.count(",") == n_cols - 1:
                    sel.append(line)
                    numbers.append(first + k)
                elif line.strip() and not line.lstrip().startswith("#"):
                    self._reject(first + k)
            rows = sel
        else:
            rows, numbers = [], []
            for k in range(i, len(lines)):
                tokens = lines[k].split()
                if not tokens or tokens[0].startswith("#"):
                    continue
                if len(tokens) != n_cols:
                    self._reject(first + k)
                    continue
                rows.append(tokens)
                numbers.append(first + k)

        if not rows:
            return 0

        try:
            if self.format == "csv":
                block = np.array(",".join(rows).split(","), dtype=float).reshape(-1, n_cols)
            else:
                block = np.array(rows, dtype=float)
        except ValueError:
            # isolate the lines that are not numbers
            good = []
            for row, number in zip(rows, numbers):
                tokens = row.split(",") if self.format == "csv" else row
                try:
                    good.append([float(t) for t in tokens])
                except ValueError:
                    self._reject(number)
            if not good:
                return 0
            block = np.array(good, dtype=float)

        self._append(block)
        return block.shape[0]


    def _read_header_line(self, s):
        """
        Process a header line. Return True if the line belonged to the header.
        """
        if self.format == "csv":
            titles = s.split(",")
            self.x_kind = _x_kind(titles[0])
            self._set_columns(titles[1:])
            self._header_done = True
            return True

        # DAT format: comment lines, column titles in "#COLUMN_TITLES:"
        if s.startswith("#"):
            body = s[1:].strip()
            if body.startswith("COLUMN_TITLES:"):
                titles = body[len("COLUMN_TITLES:"):].split("|")
                self.x_kind = _x_kind(titles[0])
                self._set_columns(titles[1:])
            elif "Time step number" in body:
                self._dat_columns_kind = ITERATION
            elif "Physical time" in body:
                self._dat_columns_kind = TIME
            return True

        # a line that is not numbers: legend line written without "#" (older
        # residuals.dat files), its words are the column titles
        tokens = s.split()
        try:
            [float(t) for t in tokens]
        except ValueError:
            if not self.names and self._dat_legend is None:
                self._dat_legend = tokens
                return True

        # first data line
        if not self.names:
            n = len(tokens) - 1
            legend = self._dat_legend
            if legend and len(legend) >= n + 1:
                # one title per column; the words in excess belong to the
                # title of the abscissa ("Time step Velocity Pressure")
                k = len(legend) - n
                self.x_kind = _x_kind(" ".join(legend[:k]))
                self._set_columns(legend[k:])
            else:
                # no column titles: number the columns
                self._set_columns([str(i + 1) for i in range(n)])
                self.x_kind = self._dat_columns_kind or TIME
        self._header_done = True
        return False


    def _set_columns(self, titles):
        names, coords = [], []
        for t in titles:
            name, xyz = _split_name_coords(t)
            names.append(name)
            coords.append(xyz)
        self.names = names
        if names and all(c is not None for c in coords):
            self.coords = np.array(coords)
        self._data = np.empty((1024, len(names) + 1))


    def _reject(self, line_number):
        self.n_rejected += 1
        self.last_rejected = line_number


    def _append(self, block):
        n_new = block.shape[0]
        if self._n + n_new > self._data.shape[0]:
            capacity = max(2 * self._data.shape[0], self._n + n_new)
            data = np.empty((capacity, self._data.shape[1]))
            data[:self._n] = self._data[:self._n]
            self._data = data
        self._data[self._n:self._n + n_new] = block
        self._n += n_new


    def set_coords_from_file(self, path):
        """
        Use probe coordinates from a "*_coords.csv" file if the header gave
        none and the number of points matches.
        """
        if self.coords is not None or not self.names:
            return
        try:
            if os.path.getsize(path) == 0:       # being written
                return
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")  # header only so far
                xyz = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
        except (OSError, ValueError):
            return
        if xyz.shape == (len(self.names), 3):
            self.coords = xyz

#-------------------------------------------------------------------------------
# Time plot files of a run
#-------------------------------------------------------------------------------

class RunTimePlots(object):
    """
    Time plot files of a run directory: residuals.csv (or .dat) at the top
    level and the probe files monitoring/probes_*.csv (or .dat).
    Files are keyed by their name without extension ("residuals",
    "probes_Pressure"...).
    """

    def __init__(self, run_dir):
        self.run_dir = run_dir
        self.files = {}


    def scan(self):
        """
        Look for time plot files not known yet (the solver may create them
        after the first time step). Return the keys of the new files.
        """
        found = []

        for ext in (".csv", ".dat"):
            p = os.path.join(self.run_dir, "residuals" + ext)
            if os.path.isfile(p):
                found.append(("residuals", p))
                break

        mon_dir = os.path.join(self.run_dir, "monitoring")
        try:
            mon_files = sorted(os.listdir(mon_dir)) if os.path.isdir(mon_dir) else []
        except OSError:
            mon_files = []                 # tried again at the next scan
        if mon_files:
            for f in mon_files:
                base, ext = os.path.splitext(f)
                if ext not in (".csv", ".dat") or not base.startswith("probes_") \
                   or base.endswith("_coords"):
                    continue
                found.append((base, os.path.join(mon_dir, f)))

        new_keys = []
        for key, path in found:
            if key not in self.files:
                self.files[key] = TimePlotFile(path)
                new_keys.append(key)
        return new_keys


    def update(self):
        """
        Scan for new files and read what was appended to all files.
        Return a dictionary {key: number of new rows} for the files that
        received rows.
        """
        self.scan()
        changed = {}
        for key, tp in self.files.items():
            # a file that cannot be read is left out (its "error" says why)
            # and read again at the next update, the other files are read
            try:
                n = tp.update()
                if tp.coords is None and tp.names and key.startswith("probes_"):
                    # retried until found: the file may be written after the probes
                    tp.set_coords_from_file(os.path.join(os.path.dirname(tp.path),
                                                         "probes_coords.csv"))
                tp.error = None
            except Exception as e:
                tp.error = read_error(e)
                continue
            if n > 0:
                changed[key] = n
        return changed

#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------

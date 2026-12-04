# monitor: displays and updates the residuals of the su2 history file in a window.
# Requires PyQt5, matplotlib, numpy and pandas; launch with 'SU2_MON' next to this file.
import csv
import io
import os.path
import re
import sys

import matplotlib
import matplotlib.figure
import numpy as np
import pandas as pd
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qt5agg import NavigationToolbar2QT as NavigationToolbar
from PyQt5 import QtCore
from PyQt5.QtGui import QIcon
from PyQt5.QtWidgets import (
    QApplication,
    QCheckBox,
    QFileDialog,
    QFrame,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QPushButton,
    QScrollArea,
    QSplitter,
    QTabBar,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

matplotlib.rcParams["lines.linewidth"] = 2
matplotlib.rcParams["axes.labelsize"] = 20
matplotlib.rcParams["xtick.labelsize"] = 20
matplotlib.rcParams["ytick.labelsize"] = 20
matplotlib.rcParams["axes.linewidth"] = 1.6
for axis in ("xtick", "ytick"):
    matplotlib.rcParams[axis + ".major.size"] = 10.5
    matplotlib.rcParams[axis + ".major.width"] = 1.6
    matplotlib.rcParams[axis + ".minor.size"] = 6
    matplotlib.rcParams[axis + ".minor.width"] = 1.2
matplotlib.rcParams["legend.fontsize"] = 20

RESIDUAL_PATTERN = re.compile("rms|Res")
COEFFICIENT_PATTERN = re.compile("^(CD|CL|CMx|CMy|CMz|CFx|CFy|CFz)$")
# inner counter: first of these present in the history, else the row number from 1
ITERATION_COLUMNS = ("Inner_Iter", "Outer_Iter")
COUNTER_COLUMNS = ("Inner_Iter", "Outer_Iter", "Time_Iter")
# every column not matched by the residual and coefficient patterns, nor a counter
OTHER_PATTERN = re.compile(
    f"^(?!.*(?:{RESIDUAL_PATTERN.pattern}))(?!{COEFFICIENT_PATTERN.pattern})"
    f"(?!(?:{'|'.join(COUNTER_COLUMNS)})$)"
)
INNER_COLUMN = "Inner_Iter"
OUTER_COLUMN = "Outer_Iter"
TIME_COLUMN = "Time_Iter"
MAX_POINTS = 4000
READ_BLOCK_BYTES = 32 * 1024 * 1024
UPDATE_INTERVAL_MS = 1000
INNER_TIP = "Plot every inner iteration, not only the last one of each step"
LOGO_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "logoSU2.png")


# silences the KDE file dialog warning about the missing ThumbCreator service
def silenceKdeServiceWarnings():
    rules = os.environ.get("QT_LOGGING_RULES", "")
    os.environ["QT_LOGGING_RULES"] = (
        rules + ";" if rules else ""
    ) + "kf.service.services=false"


def cleanName(name):
    return name.replace('"', "").replace(" ", "").replace("VARIABLES=", "")


# ############################################################### #
# ############################################################### #
# ############################################################### #
class HistoryReader:
    """incremental reader of the columns of an su2 history file matching a name pattern"""

    def __init__(self, filename, pattern=RESIDUAL_PATTERN):
        self.filename = filename
        self.pattern = pattern
        self.version = 0
        self.reset()

    def reset(self):
        self.offset = 0
        self.cols = None
        self.iter_col = None
        self.time_col = None
        self.outer_col = None
        self.has_inner_col = False
        self.names = []
        self.buf = np.empty((1024, 0))
        self.iters = np.empty(1024)
        self.times = np.empty(1024)
        self.outers = np.empty(1024)
        self.n = 0
        self.version += 1
        self.readHeader()

    # header is the first line, or the line after TITLE and after a bare 'VARIABLES = \' line;
    # an optional ZONE line may follow it
    def readHeader(self):
        try:
            with open(self.filename, "rb") as f:
                line = f.readline()
                if line.startswith(b"TITLE"):
                    line = f.readline()
                bare = line.partition(b"=")[2].strip() in (b"", b"\\")
                if line.startswith(b"VARIABLES") and bare:
                    line = f.readline()
                if not line.endswith(b"\n"):
                    return
                offset = f.tell()
                zone = f.readline()
                if zone.startswith(b"ZONE") and zone.endswith(b"\n"):
                    offset = f.tell()
                elif zone and not zone.endswith(b"\n"):
                    if zone.startswith(b"ZONE") or b"ZONE".startswith(zone):
                        return
            allnames = [cleanName(c) for c in next(csv.reader([line.decode()]))]
        except (OSError, UnicodeDecodeError, csv.Error, StopIteration):
            return

        self.cols = [i for i, c in enumerate(allnames) if self.pattern.search(c)]
        self.names = [allnames[i] for i in self.cols]
        self.iter_col = None
        for counter in ITERATION_COLUMNS:
            if counter in allnames:
                self.iter_col = allnames.index(counter)
                break
        self.time_col = allnames.index(TIME_COLUMN) if TIME_COLUMN in allnames else None
        self.outer_col = (
            allnames.index(OUTER_COLUMN) if OUTER_COLUMN in allnames else None
        )
        self.has_inner_col = INNER_COLUMN in allnames
        self.buf = np.empty((1024, len(self.cols)))
        self.iters = np.empty(1024)
        self.times = np.empty(1024)
        self.outers = np.empty(1024)
        self.offset = offset

    # reads the complete lines appended since the last call; returns True if rows were added
    def update(self):
        try:
            size = os.path.getsize(self.filename)
        except OSError:
            return False

        if self.cols is not None and size < self.offset:
            self.reset()
        if self.cols is None:
            self.readHeader()
            if self.cols is None:
                return False

        added = False
        while size > self.offset:
            with open(self.filename, "rb") as f:
                f.seek(self.offset)
                chunk = f.read(min(size - self.offset, READ_BLOCK_BYTES))
            end = chunk.rfind(b"\n")
            if end < 0:
                break
            try:
                wanted = sorted(
                    {
                        *self.cols,
                        *(
                            c
                            for c in (self.iter_col, self.time_col, self.outer_col)
                            if c is not None
                        ),
                    }
                )
                table = pd.read_csv(
                    io.BytesIO(chunk[: end + 1]),
                    header=None,
                    usecols=wanted,
                    dtype=np.float64,
                    on_bad_lines="skip",
                )
                rows = table[self.cols].to_numpy()
                iters = (
                    table[self.iter_col].to_numpy()
                    if self.iter_col is not None
                    else np.arange(
                        self.n + 1, self.n + len(table) + 1, dtype=np.float64
                    )
                )
                times = (
                    table[self.time_col].to_numpy()
                    if self.time_col is not None
                    else iters
                )
                outers = (
                    table[self.outer_col].to_numpy()
                    if self.outer_col is not None
                    else iters
                )
            except (pd.errors.EmptyDataError, pd.errors.ParserError, ValueError):
                break
            self.offset += end + 1
            self.append(rows, iters, times, outers)
            added = True

        if added:
            self.version += 1
        return added

    def hasTime(self):
        return self.time_col is not None

    # True once Time_Iter takes more than one value, i.e. the history is unsteady
    def timeAdvances(self):
        times = self.times[: self.n]
        return bool(self.hasTime() and self.n > 0 and times.max() > times.min())

    # counter that groups the inner iterations into steps: the first of Time_Iter and
    # Outer_Iter that advances, else the first present; None without Inner_Iter
    def stepCounter(self):
        if not self.has_inner_col or self.n == 0:
            return None
        present = []
        if self.hasTime():
            present.append(self.times[: self.n])
        if self.outer_col is not None:
            present.append(self.outers[: self.n])
        for steps in present:
            if steps.max() > steps.min():
                return steps
        return present[0] if present else None

    # True once the history holds more than one step
    def stepsAdvance(self):
        steps = self.stepCounter()
        return steps is not None and bool(steps.max() > steps.min())

    # True when some time step or outer iteration holds more than one row
    def hasInnerRows(self):
        steps = self.stepCounter()
        return steps is not None and bool(np.any(steps[1:] == steps[:-1]))

    # first row, row count and value of every group of equal step counters
    @staticmethod
    def groups(steps):
        starts = np.flatnonzero(np.r_[True, steps[1:] != steps[:-1]])
        counts = np.diff(np.r_[starts, len(steps)])
        return starts, counts, steps[starts]

    # inner iterations counted over all steps, assuming Inner_Iter restarts at 0 every step
    def cumulativeInner(self, steps):
        starts, counts, _ = self.groups(steps)
        within = np.arange(self.n) - np.repeat(starts, counts)
        if self.has_inner_col:
            within = self.iters[: self.n]
            lengths = within[starts + counts - 1] + 1
        else:
            lengths = counts
        offsets = np.r_[0, np.cumsum(lengths)[:-1]]
        return np.repeat(offsets, counts) + within

    # time step plus the fraction of the step, so the last row of a step lands on Time_Iter
    def fractionalTime(self, steps):
        starts, counts, values = self.groups(steps)
        span = counts.astype(np.float64)
        if len(span) > 1:
            span[-1] = max(span[-1], span[-2])
        within = np.arange(self.n) - np.repeat(starts, counts)
        return np.repeat(values - 1, counts) + (within + 1) / np.repeat(span, counts)

    # rows whose x value, or time step when plotted by time, is at or after 'start', and
    # their x values, thinned to MAX_POINTS;
    # without 'inner' only the last row of each time step or outer iteration is kept
    def select(self, start, byTime=False, inner=False):
        byTime = byTime and self.hasTime()
        steps = self.stepCounter()
        keep = np.ones(self.n, dtype=bool)
        first = None
        if steps is None:
            x = (self.times if byTime else self.iters)[: self.n]
            if byTime:
                keep[:-1] = x[1:] != x[:-1]
        elif inner:
            x = self.fractionalTime(steps) if byTime else self.cumulativeInner(steps)
            first = steps if byTime else None
        else:
            keep[:-1] = steps[1:] != steps[:-1]
            x = self.times[: self.n] if byTime else self.cumulativeInner(steps)
        rows = np.flatnonzero(keep & ((x if first is None else first) >= start))
        rows = rows[:: max(1, -(-len(rows) // MAX_POINTS))]
        return rows, x[rows]

    def append(self, rows, iters, times, outers):
        needed = self.n + len(rows)
        if needed > len(self.buf):
            size = max(needed, 2 * len(self.buf))
            grown = np.empty((size, self.buf.shape[1]))
            grown[: self.n] = self.buf[: self.n]
            self.buf = grown
            for name in ("iters", "times", "outers"):
                column = np.empty(size)
                column[: self.n] = getattr(self, name)[: self.n]
                setattr(self, name, column)
        self.buf[self.n : needed] = rows
        self.iters[self.n : needed] = iters
        self.times[self.n : needed] = times
        self.outers[self.n : needed] = outers
        self.n = needed


# ############################################################### #
# ############################################################### #
# ############################################################### #
class MatplotlibFigure(QWidget):
    """setup of layout with canvas and toolbar for matplotlib figure"""

    def __init__(self, pattern, ylabel, title):
        super().__init__()

        self.pattern = pattern
        self.ylabel = ylabel
        self.figure = matplotlib.figure.Figure()
        self.canvas = FigureCanvas(self.figure)
        self.toolbar = NavigationToolbar(self.canvas, self)

        self.reader = None
        self.lines = []
        self.visible = None
        self.lastkey = None

        layout = QGridLayout()
        self.setLayout(layout)

        groupbox = QGroupBox(title)
        layout.addWidget(groupbox)

        mpllayout = QVBoxLayout()
        groupbox.setLayout(mpllayout)
        mpllayout.addWidget(self.toolbar)
        mpllayout.addWidget(self.canvas)

    def setFile(self, filename):
        self.reader = HistoryReader(filename, self.pattern) if filename != "" else None
        self.visible = None
        self.lastkey = None
        self.figure.clf()
        self.lines = []
        self.canvas.draw_idle()

    def names(self):
        return self.reader.names if self.reader is not None else []

    # plots the residuals from iteration 'start' on; ymin/ymax of None means automatic range
    def plot(
        self,
        listonoff,
        normalize,
        start,
        ymin,
        ymax,
        byTime=False,
        inner=False,
        update=True,
    ):
        if self.reader is None:
            return
        if update:
            self.reader.update()

        key = (
            tuple(listonoff),
            normalize,
            start,
            ymin,
            ymax,
            byTime,
            inner,
            self.reader.version,
        )
        if key == self.lastkey:
            return
        self.lastkey = key

        names = self.reader.names
        shown = [i for i in range(min(len(listonoff), len(names))) if listonoff[i]]
        ax = self.figure.axes[0] if self.figure.axes else self.figure.add_subplot(111)

        rebuild = self.visible != [names[i] for i in shown]
        if rebuild:
            self.visible = [names[i] for i in shown]
            ax.clear()
            ax.set_ylabel(self.ylabel)
            self.lines = [ax.plot([], [], label=names[i])[0] for i in shown]

        if byTime and self.reader.hasTime():
            ax.set_xlabel("time iterations")
        elif self.reader.stepsAdvance():
            ax.set_xlabel("cumulative inner iterations")
        else:
            ax.set_xlabel("iterations")
        n = self.reader.n
        rows, x = self.reader.select(start, byTime, inner)
        for line, i in zip(self.lines, shown):
            y = self.reader.buf[rows, i]
            if normalize and n > 1 and abs(self.reader.buf[1, i]) > 1e-6:
                y = 1 + y - self.reader.buf[1, i]
            line.set_data(x, y)
            line.set_marker("o" if len(x) == 1 else "None")

        ax.set_autoscaley_on(True)
        ax.relim()
        ax.autoscale_view()
        if ymin is not None or ymax is not None:
            low, high = ax.get_ylim()
            low = low if ymin is None else ymin
            high = high if ymax is None else ymax
            if low < high:
                ax.set_ylim(low, high)

        if rebuild:
            if self.lines:
                ax.legend(
                    bbox_to_anchor=(1.01, 1),
                    loc="upper left",
                    prop={"size": 6, "weight": "bold"},
                    borderaxespad=None,
                )
            self.figure.tight_layout()

        self.canvas.draw_idle()


# ############################################################### #
# ############################################################### #
# ############################################################### #
class MainApp(QMainWindow):
    """Create the main window"""

    def __init__(self):

        super().__init__()
        self.title = "SU2 convergence monitor"

        # start at top left corner of the screen
        self.left = 0
        self.top = 0

        # set initial window height and width
        self.width = 1280
        self.height = 780

        # set the styles of fonts etc.
        self.setStyleSheet("font-size: 12pt")

        # user interface
        self.makeUI()

    def makeUI(self):
        # set window geometry
        self.setWindowTitle(self.title)
        self.setWindowIcon(QIcon(LOGO_FILE))
        self.setGeometry(self.left, self.top, self.width, self.height)

        # generate the tab layout
        self.table_widget = MyTableWidget()
        self.setCentralWidget(self.table_widget)

        self.show()


# ############################################################### #
# ############################################################### #
# ############################################################### #
class PlotTab(QWidget):
    """one tab with the buttons, the data selection and the plot of a group of history columns"""

    def __init__(self, owner, pattern, ylabel, title, checked=True):
        super().__init__()
        self.owner = owner
        self.pattern = pattern
        self.ylabel = ylabel
        self.checked = checked
        self.normalize = False
        self.chkbx = []
        self.chkbx_names = []
        self.inner_advance = False
        self.make_tab(title)

    def setFile(self, filename, label, tooltip):
        self.show_filename.setText(label)
        self.show_filename.setToolTip(tooltip)
        self.figure.setFile(filename)
        self.update_chkbx(self.figure.names())
        self.plot_data()

    # the switch is enabled, and on by default, only when Time_Iter advances in the history
    def updateTimeSwitch(self):
        reader = self.figure.reader
        has = reader is not None and reader.timeAdvances()
        if has != self.btn_time.isEnabled() or not has:
            self.btn_time.setEnabled(has)
            self.btn_time.setChecked(has)

    # enabled when some step holds several inner rows; checked by default until a
    # second step appears, the tooltip gives the reason when greyed out
    def updateInnerSwitch(self):
        reader = self.figure.reader
        has = reader is not None and reader.hasInnerRows()
        advance = reader is not None and reader.stepsAdvance()
        if reader is None or has:
            reason = INNER_TIP
        elif not reader.has_inner_col:
            reason = "Not available: no Inner_Iter column, add ITER to HISTORY_OUTPUT"
        elif reader.stepCounter() is None:
            reason = "Every row of the history is an inner iteration"
        else:
            reason = "Not available: one row per time step, set HISTORY_WRT_FREQ_INNER"
        self.btn_inner.setToolTip(reason)
        if (
            has != self.btn_inner.isEnabled()
            or advance != self.inner_advance
            or not has
        ):
            self.btn_inner.setEnabled(has)
            self.btn_inner.setChecked(
                (has and not advance)
                or (
                    reader is not None
                    and reader.has_inner_col
                    and not has
                    and not advance
                )
            )
        self.inner_advance = advance

    def setRunning(self, running):
        self.btn_plot_data.setText("stop" if running else "start")
        self.btn_plot_data.setToolTip(
            "Click to stop real time data gathering"
            if running
            else "Click to start real time data gathering"
        )

    # ################################### #
    # checkboxes for all the individual residual lines of the variables
    def update_chkbx(self, names):
        while self.chk_layout.count():
            widget = self.chk_layout.takeAt(0).widget()
            widget.setParent(None)
            widget.deleteLater()

        self.chkbx = []
        for name in names:
            box = QCheckBox(name)
            box.setChecked(self.checked)
            box.toggled.connect(self.changedata)
            self.chk_layout.addWidget(box)
            self.chkbx.append(box)
        self.chkbx_names = list(names)

    # ################################### #
    def update_normalize(self, state):
        self.normalize = state == QtCore.Qt.Checked
        self.changedata()

    # ################################### #
    def make_tab(self, title):

        self.figure = MatplotlibFigure(self.pattern, self.ylabel, title)

        """file dialog section"""
        self.btn_openfile = QPushButton("Select File")
        self.btn_openfile.clicked.connect(self.owner.getfile)
        self.show_filename = QLabel("No file selected")
        self.btn_openfile.setToolTip(
            "click to select the file containing the residual data"
        )

        """button section"""
        # temporarily stop the realtime update
        self.btn_plot_data = QPushButton("stop")
        self.btn_plot_data.setToolTip("Click to stop real time data gathering")
        self.btn_plot_data.clicked.connect(self.owner.timer_startstop)

        self.btn_normalize = QCheckBox("Normalize")
        self.btn_normalize.setToolTip(
            "Normalize all residuals with the value at iteration 1 "
        )
        self.btn_normalize.stateChanged.connect(self.update_normalize)

        """plot range section"""
        self.edit_start = QLineEdit()
        self.edit_start.setPlaceholderText("1")
        self.edit_start.setToolTip("First iteration shown in the plot")
        self.edit_ymin = QLineEdit()
        self.edit_ymin.setPlaceholderText("auto")
        self.edit_ymin.setToolTip(
            "Lower limit of the y-axis, empty for automatic range"
        )
        self.edit_ymax = QLineEdit()
        self.edit_ymax.setPlaceholderText("auto")
        self.edit_ymax.setToolTip(
            "Upper limit of the y-axis, empty for automatic range"
        )

        range_layout = QGridLayout()
        for row, (label, edit) in enumerate(
            [
                ("start it.", self.edit_start),
                ("y min", self.edit_ymin),
                ("y max", self.edit_ymax),
            ]
        ):
            edit.editingFinished.connect(self.changedata)
            range_layout.addWidget(QLabel(label), row, 0)
            range_layout.addWidget(edit, row, 1)

        self.chk_layout = QVBoxLayout()

        self.btn_time = QCheckBox("Time iterations")
        self.btn_time.setToolTip(
            "Plot against Time_Iter (last inner iteration of each step) instead of inner iterations"
        )
        self.btn_time.setEnabled(False)
        self.btn_time.stateChanged.connect(lambda _: self.changedata())

        self.btn_inner = QCheckBox("Inner iterations")
        self.btn_inner.setToolTip(INNER_TIP)
        self.btn_inner.setEnabled(False)
        self.btn_inner.stateChanged.connect(lambda _: self.changedata())

        # now we add all the buttons in a vertical list
        self.btn_layout = QVBoxLayout()
        self.btn_layout.addWidget(self.btn_openfile)
        self.btn_layout.addWidget(self.show_filename)
        self.btn_layout.addWidget(self.btn_plot_data)
        self.btn_layout.addWidget(self.btn_normalize)
        self.btn_layout.addWidget(self.btn_time)
        self.btn_layout.addWidget(self.btn_inner)
        self.btn_layout.addLayout(range_layout)

        # the checkboxes scroll, so any number of columns stays reachable
        chk_container = QWidget()
        chk_outer = QVBoxLayout(chk_container)
        chk_outer.addLayout(self.chk_layout)
        chk_outer.addStretch()
        chk_scroll = QScrollArea()
        chk_scroll.setWidgetResizable(True)
        chk_scroll.setWidget(chk_container)
        self.btn_layout.addWidget(chk_scroll, 1)

        """left-side layout"""
        left = QFrame()
        left.setLayout(self.btn_layout)

        # combine the buttons and the canvas in a splitter layout
        splitter1 = QSplitter(QtCore.Qt.Horizontal)
        splitter1.addWidget(left)
        splitter1.addWidget(self.figure)
        splitter1.setSizes([75, 700])

        """master layout of tab"""
        self.tab = QWidget()
        self.tab.layout = QHBoxLayout()
        self.tab.layout.addWidget(splitter1)
        self.tab.setLayout(self.tab.layout)

        self.layout = QVBoxLayout(self)
        self.layout.addWidget(self.tab)

    # ################################### #
    @staticmethod
    def parse(edit, convert):
        try:
            return convert(edit.text().strip())
        except ValueError:
            return None

    def draw(self, update):
        start = self.parse(self.edit_start, lambda t: int(float(t)))
        self.figure.plot(
            [c.isChecked() for c in self.chkbx],
            self.normalize,
            1 if start is None else start,
            self.parse(self.edit_ymin, float),
            self.parse(self.edit_ymax, float),
            self.btn_time.isChecked(),
            self.btn_inner.isChecked(),
            update=update,
        )

    # ################################### #
    def plot_data(self):
        if self.figure.reader is not None:
            self.figure.reader.update()
            if self.figure.names() != self.chkbx_names:
                self.update_chkbx(self.figure.names())
        self.updateTimeSwitch()
        self.updateInnerSwitch()
        self.draw(update=False)

    # ################################### #
    # redraw from the cached data after a change of the plot settings
    def changedata(self):
        self.draw(update=False)


# ############################################################### #
# ############################################################### #
# ############################################################### #
class MyTableWidget(QWidget):
    """holds the tabs and the shared file name and update timer"""

    def __init__(self):

        super().__init__()
        self.layout = QVBoxLayout(self)

        # initialization of the filename containing the history data
        self.filename = ""

        self.filelabel = ""
        self.tabs = QTabWidget()
        self.tabs.resize(600, 600)
        self.tabs.setTabsClosable(True)

        self.plottabs = [
            PlotTab(self, RESIDUAL_PATTERN, "residuals", "Convergence"),
            PlotTab(self, COEFFICIENT_PATTERN, "coefficients", "Coefficients"),
        ]
        self.tabs.addTab(self.plottabs[0], "Convergence plot")
        self.tabs.addTab(self.plottabs[1], "Coefficients plot")

        # a '+' tab at the end adds a tab with the remaining columns when selected
        self.tabs.addTab(QWidget(), "+")
        self.tabs.tabBar().setTabToolTip(
            self.tabs.count() - 1, "Add a tab with the other history fields"
        )
        for index in range(self.tabs.count()):
            self.tabs.tabBar().setTabButton(index, QTabBar.RightSide, None)
        self.tabs.currentChanged.connect(self.tab_selected)
        self.tabs.tabCloseRequested.connect(self.close_tab)

        self.layout.addWidget(self.tabs)
        self.setLayout(self.layout)

        # setup a timer for plot update every 'UPDATE_INTERVAL_MS' ms
        self.timer = QtCore.QTimer()
        self.timer.setInterval(UPDATE_INTERVAL_MS)
        self.timer.timeout.connect(self.plot_data)
        self.timer.start()

    # ################################### #
    def tab_selected(self, index):
        if index == self.tabs.count() - 1:
            self.add_other_tab()

    # unchecked by default, as the other fields differ widely in magnitude
    def add_other_tab(self):
        tab = PlotTab(self, OTHER_PATTERN, "value", "Other", checked=False)
        self.plottabs.append(tab)
        index = self.tabs.insertTab(self.tabs.count() - 1, tab, "Other fields")
        tab.setFile(self.filename, self.filelabel, self.filename)
        tab.setRunning(self.timer.isActive())
        self.tabs.setCurrentIndex(index)

    def close_tab(self, index):
        tab = self.tabs.widget(index)
        self.tabs.setCurrentIndex(max(index - 1, 0))
        self.tabs.removeTab(index)
        self.plottabs.remove(tab)
        tab.deleteLater()

    # ################################### #
    # file dialog for monitor input
    def getfile(self):

        fname = QFileDialog.getOpenFileName(
            self,
            "Open file",
            os.path.join(os.getcwd(), "history.csv"),
            filter="csv files (*.csv)\n" "dat files (*.dat)\n" "all files (*)",
        )
        if fname[0] == "":
            return

        self.filename = fname[0]
        fn = os.path.basename(self.filename)
        fb = os.path.basename(os.path.dirname(self.filename))
        self.filelabel = os.path.join(fb, fn)
        for tab in self.plottabs:
            tab.setFile(self.filename, self.filelabel, self.filename)

    # ################################### #
    # start or stop the realtime update of all tabs
    def timer_startstop(self):
        if self.timer.isActive():
            self.timer.stop()
        else:
            self.timer.start()
        for tab in self.plottabs:
            tab.setRunning(self.timer.isActive())

    # ################################### #
    def plot_data(self):
        for tab in self.plottabs:
            tab.plot_data()


# ############################################################### #
# ############################################################### #
# ############################################################### #
if __name__ == "__main__":

    def run_app():
        silenceKdeServiceWarnings()
        app = QApplication(sys.argv)
        app.setDesktopFileName("su2-monitor")
        app.setWindowIcon(QIcon(LOGO_FILE))
        mainWin = MainApp()
        mainWin.show()
        app.exec_()

    run_app()

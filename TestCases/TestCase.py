#!/usr/bin/env python

## \file TestCase.py
#  \brief Python class for automated regression testing of SU2 examples
#  \author A. Aranake, A. Campos, T. Economon, T. Lukaczyk, S. Padron
#  \version 8.6.0 "Harrier"
#
# SU2 Project Website: https://su2code.github.io
#
# The SU2 Project is maintained by the SU2 Foundation
# (http://su2foundation.org)
#
# Copyright 2012-2026, SU2 Contributors (cf. AUTHORS.md)
#
# SU2 is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public
# License as published by the Free Software Foundation; either
# version 2.1 of the License, or (at your option) any later version.
#
# SU2 is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
# Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public
# License along with SU2. If not, see <http://www.gnu.org/licenses/>.
from __future__ import print_function, division, absolute_import
import time, os, subprocess, datetime, sys
import difflib
import platform
import argparse


def print_vals(vals, name="Values"):
    """Print an array of floats."""
    print(name + ': ' + ', '.join('{:f}'.format(v) for v in vals))

def read_lines(filename, binary=False):
    """ Lines of a text file, or of a hex dump (32 bytes per line) of a binary file. """
    if not binary:
        with open(filename, 'r') as f:
            return f.readlines()
    with open(filename, 'rb') as f:
        data = f.read()
    return [data[i:i + 32].hex() + '\n' for i in range(0, len(data), 32)]

def exact_file_diff(reference_file, test_file, binary=False):
    """ Unified diff of two files, trailing whitespace ignored. Empty if they match. """
    fromlines = [line.rstrip() + '\n' for line in read_lines(reference_file, binary)]
    tolines = [line.rstrip() + '\n' for line in read_lines(test_file, binary)]
    return list(difflib.unified_diff(fromlines, tolines, reference_file, test_file))

def is_float(test_string):
    try:
        float(test_string)
        return True
    except ValueError:
        return False

def parse_args(description: str):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('--tsan', action='store_true', help='Run thread sanitizer tests. Requires a tsan-enabled SU2 build.')
    parser.add_argument('--asan', action='store_true', help='Run address sanitizer tests. Requires an asan-enabled SU2 build.')
    parser.add_argument('--tapetests', action='store_true', help='Run discrete adjoint tests in tape debug mode. Requires a SU2_CFD_AD build with Tag reverse type.')
    return parser.parse_args()

class TestCase:

    class Command:
        """ Split a command into launch part, the executable itself and parameters.

        Attributes
        ----------
        launch : str
            e.g. "mpirun -n 2", possibly empty
        exec : str
            e.g. "SU2_CFD", must be suitable to identify the processes started by the command
        param : str
            e.g. "-t 2", possibly empty
        """

        def __init__(self, launch = "", exec = "", param = ""):
            self.launch = launch
            self.exec = exec
            self.param = param

        def empty(self):
            return self.launch == "" and self.exec == "" and self.param == ""

        def assemble(self):
            assert self.exec != ""
            return " ".join([part for part in [self.launch, self.exec, self.param] if part != ""])

        def allow_mpi_as_root(self):
            if os.geteuid() == 0:
                if self.launch.startswith('mpirun'):
                    self.launch = self.launch.replace('mpirun', 'mpirun --allow-run-as-root')

        def killall(self):
            """ Issues a shell command that kills all processes matching self.exec, except this process. """
            os.system('pgrep %s | grep -vx %d | xargs kill -9' % (self.exec, os.getpid()))

    def __init__(self,tag_in):

        self.tag  = tag_in  # Input, string tag that identifies this run

        # Configuration file path/filename
        self.cfg_dir  = "."
        self.cfg_file = "default.cfg"

        # Indicate if the test is unsteady
        self.unsteady = False

        # Indicate if the test is a polar run
        self.polar = False

        # Indicate whether to disable restart
        self.no_restart = False

        # Indicate whether the new output is used
        self.new_output = True

        # multizone problem
        self.multizone = False

        # Indicate tapetest mode
        self.enabled_with_tapetests = False

        # The test condition. These must be set after initialization
        self.test_iter = 1
        self.inner_iter = None
        self.ntest_vals = 4
        self.test_vals = []
        self.tapetest_vals = []
        self.test_vals_aarch64 = []
        self.cpu_arch = platform.machine().casefold()
        self.enabled_on_cpu_arch = ["x86_64","amd64","aarch64","arm64"]
        self.enabled_with_tsan = True
        self.enabled_with_asan = True
        self.enabled_with_regular = True # Set to False for a case that should only run under a sanitizer,
                                          # e.g. one added purely to exercise a sanitizer-only finding.
        self.command = self.Command()
        self.timeout = 0
        self.tol = 0.0
        self.tol_aarch64 = 0.0
        self.tapetest_tol = 0
        self.tol_file_percent = 0.0
        self.comp_threshold = 0.0

        # Options for file-comparison tests
        self.reference_file = "of_grad.dat.ref"
        self.reference_file_aarch64 = ""
        self.test_file      = "of_grad.dat"
        self.binary_file = False  # Compare a binary test_file exactly, as a hex dump
        self.extra_files = []  # (test_file, reference_file, binary) of the same run, compared exactly

    def run_test(self, with_tsan=False, with_asan=False, with_tapetests=False):

        # Check whether this test is valid and can be continued
        if not self.is_enabled(with_tsan, with_asan, with_tapetests):
            return True

        print('==================== Start Test: %s ===================='%self.tag)
        passed       = True
        exceed_tol   = False
        timed_out    = False
        iter_missing = True
        start_solver = True
        tapetest_out = True

        # if root, add flag to mpirun
        self.command.allow_mpi_as_root()

        # Adjust the number of iterations in the config file
        if len(self.test_vals) != 0:
            self.adjust_iter(with_tsan, with_asan)

        # Check for disabling the restart
        if self.no_restart:
            self.disable_restart()

        # Assemble the shell command to run SU2
        if len(self.test_vals) != 0:
            logfilename = '%s.log' % os.path.splitext(self.cfg_file)[0]
        else:
            logfilename = '%s_check.log' % os.path.splitext(self.cfg_file)[0]

        # Check for polar calls
        if self.polar:
            shell_command = "%s > %s" % (self.command.assemble(), logfilename)
        else:
            shell_command = "%s %s > %s 2>&1" % (self.command.assemble(), self.cfg_file, logfilename)

        self.adjust_test_data()

        # Run SU2
        workdir = os.getcwd()
        os.chdir(self.cfg_dir)
        print(os.getcwd())

        if hasattr(self, "decompress") and self.decompress:
            print("--- Decompressing grid file: " + self.grid_file + ".gz")
            import gzip, shutil
            with gzip.open(self.grid_file + ".gz", "rb") as f_in:
                with open(self.grid_file, "wb") as f_out:
                    shutil.copyfileobj(f_in, f_out)
            print("--- Decompression completed!")

        start   = datetime.datetime.now()
        process = subprocess.Popen(shell_command, shell=True)  # This line launches SU2

        # check for timeout
        while process.poll() is None:
            time.sleep(0.1)
            now = datetime.datetime.now()
            running_time = (now - start).seconds
            if running_time > self.timeout:
                try:
                    process.kill()
                    self.command.killall() # In case of parallel execution
                except AttributeError: # popen.kill apparently fails on some versions of subprocess... the killall command should take care of things!
                    pass
                timed_out = True
                passed    = False

        delta_vals = []
        sim_vals = []

        if not with_tsan and not with_asan and not with_tapetests: # Sanitizer findings result in non-zero return code, no need to examine the output. Tapetest output is examined separately.
            # Examine the output
            with open(logfilename,'r') as f:
                output = f.readlines()
            if not timed_out and len(self.test_vals) != 0:
                start_solver = False
                for line in output:
                    if not start_solver: # Don't bother parsing anything before --Start solver ---
                        if line.find('Begin Solver') > -1:
                            start_solver=True
                    else:   # Found the --Begin solver --- line; parse the input
                        if self.new_output or self.multizone:
                            raw_data = line.strip() # Strip removes whitespaces head-tail
                            raw_data = raw_data[1:-1].split('|') # Remove heat-tail bars before splitting
                        else:
                            raw_data = line.split()
                        try:
                            iter_number = int(raw_data[0])
                            if self.unsteady and not self.multizone and not self.new_output:
                                iter_number = int(raw_data[1])
                            data = raw_data[len(raw_data) - len(self.test_vals):]
                        except ValueError:
                            continue
                        except IndexError:
                            continue

                        if iter_number == self.test_iter:  # Found the iteration number we're checking for
                            iter_missing = False
                            if not len(self.test_vals)==len(data):   # something went wrong... probably bad input
                                print("Error in test_vals!")
                                passed = False
                                break
                            for j in range(len(data)):
                                sim_vals.append( float(data[j]) )
                                delta_vals.append( abs(float(data[j])-self.test_vals[j]) )
                                if isinstance(self.tol, list):
                                    if delta_vals[j] > self.tol[j]:
                                        exceed_tol = True
                                        passed     = False
                                else:
                                    if delta_vals[j] > self.tol:
                                        exceed_tol = True
                                        passed     = False
                            break
                        else:
                            iter_missing = True

                if not start_solver:
                    passed = False

                if iter_missing:
                    passed = False

        # Write the test results
        #for j in output:
        #  print(j)

        if with_tapetests and self.enabled_with_tapetests: # examine the tapetest output
            with open(logfilename,'r') as f:
                output = f.readlines()
            if not timed_out and len(self.tapetest_vals) != 0:
                tapetest_out = False
                for line in output:
                    if not tapetest_out: # Don't bother parsing anything before "Total number of tape inconsistencies"
                        if line.find('Total number of tape inconsistencies:') > -1:
                            tapetest_out = True
                            raw_data = line.split(':') # Split line into description and the string representing the number of errors
                            data = raw_data[1].strip() # Clear the string representing the number of errors (for now, expecting a single integer, but zone-wise error numbers are planned)

                            if not len(self.tapetest_vals)==len(data):   # something went wrong... probably bad input
                                print("Error in tapetest_vals!")
                                passed = False
                                break
                            for j in range(len(data)):
                                sim_vals.append( int(data[j]) )
                                delta_vals.append( abs(int(data[j])-self.tapetest_vals[j]) )
                                if delta_vals[j] > self.tapetest_tol:
                                    exceed_tol = True
                                    passed     = False

                if not tapetest_out:
                    passed = False


        process.communicate()
        if process.returncode != 0:
            passed = False
        if passed:
            print("%s: PASSED"%self.tag)
        else:
            print("%s: FAILED"%self.tag)
            print('Output for the failed case')
            subprocess.call(['cat', logfilename])

        print('execution command: %s' % shell_command)

        if timed_out:
            print('ERROR: Execution timed out. timeout=%d'%self.timeout)

        if exceed_tol:
            print(f'ERROR: Difference between computed input and test_vals exceeded tolerance. TOL={self.tol}')

        if not start_solver and not with_tapetests:
            print('ERROR: The code was not able to get to the "Begin solver" section.')

        if not tapetest_out and with_tapetests:
            print('ERROR: The code was not able to get to the "Total number of tape inconsistencies" line.')

        if not with_tsan and not with_asan and not with_tapetests and iter_missing:
            print('ERROR: The iteration number %d could not be found.'%self.test_iter)

        print('CPU architecture=%s' % self.cpu_arch)

        if len(self.test_vals) != 0 and not with_tapetests:
            print('test_iter=%d' % self.test_iter)

            print_vals(self.test_vals, name="test_vals (stored)")

            print_vals(sim_vals, name="sim_vals (computed)")

            print_vals(delta_vals, name="delta_vals")

        print('test duration: %.2f min'%(running_time/60.0))
        print('==================== End Test: %s ====================\n'%self.tag)

        sys.stdout.flush()
        os.chdir(workdir)
        return passed

    def run_filediff(self, with_tsan=False, with_asan=False, with_tapetests=False):

        if not self.is_enabled(with_tsan, with_asan, with_tapetests):
            return True

        print('==================== Start Test: %s ===================='%self.tag)
        passed       = True
        timed_out    = False

        # Adjust the number of iterations in the config file
        self.adjust_iter(with_tsan, with_asan)

        self.adjust_test_data()

        # if root, add flag to mpirun
        self.command.allow_mpi_as_root()

        # Assemble the shell command to run
        logfilename = '%s.log' % os.path.splitext(self.cfg_file)[0]
        shell_command = "%s %s > %s 2>&1" % (self.command.assemble(), self.cfg_file, logfilename)

        # Run SU2
        workdir = os.getcwd()
        os.chdir(self.cfg_dir)
        print(os.getcwd())
        start   = datetime.datetime.now()
        process = subprocess.Popen(shell_command, shell=True)  # This line launches SU2

        # check for timeout
        while process.poll() is None:
            time.sleep(0.1)
            now = datetime.datetime.now()
            running_time = (now - start).seconds
            if running_time > self.timeout:
                try:
                    process.kill()
                    self.command.killall()  # In case of parallel execution
                except AttributeError: # popen.kill apparently fails on some versions of subprocess... the killall command should take care of things!
                    pass
                timed_out = True
                passed    = False

        # Check for error output from that process
        if process.poll() != 0:
            passed = False
            print("ERROR")
            print("Output from the failed case:")
            subprocess.call(["cat", logfilename])

        if not with_tsan and not with_asan: # sanitizer tests only check the return code, no need to compare outputs
            diff_time_start = datetime.datetime.now()
            if not timed_out and passed:
                # Compare files
                fromfile = self.reference_file
                tofile = self.test_file
                # Initial value s.t. will fail if it does not get to diff step
                diff = ''
                try:
                    fromdate = time.ctime(os.stat(fromfile).st_mtime)
                    fromlines = read_lines(fromfile, self.binary_file)
                    try:
                        todate = time.ctime(os.stat(tofile).st_mtime)
                        tolines = read_lines(tofile, self.binary_file)

                        # If file tolerance is set to 0, make regular diff
                        if self.tol_file_percent == 0.0 or self.binary_file:
                            # Strip trailing whitespace but keep newline for difflib
                            fromlines = [line.rstrip() + '\n' for line in fromlines]
                            tolines = [line.rstrip() + '\n' for line in tolines]
                            diff = list(difflib.unified_diff(fromlines, tolines, fromfile, tofile, fromdate, todate))

                        # Else test word by word with given tolerance
                        else:

                            diff = []
                            max_delta = 0
                            compare_counter = 0
                            ignore_counter = 0

                            # Assert that both files have the same number of lines
                            if len(fromlines) != len(tolines):
                                stringerr = "ERROR: Number of lines in " + str(fromfile) + " and " + str(tofile) + " differ: " + str(len(fromlines)) + " vs " + str(len(tolines)) + "."
                                diff = [stringerr]
                                print("generated file = ")
                                for i_line in tolines:
                                    print(i_line)
                                for i_line in fromlines:
                                    print(i_line)

                                passed = False

                            # Loop through all lines
                            for i_line in range(0, len(fromlines)):

                                if passed == False: break

                                # Extract next line and split it
                                from_line = fromlines[i_line].split()
                                to_line = tolines[i_line].split()

                                # Assert that both lines have the same number of words
                                if len(from_line) != len(to_line):
                                    diff = ["ERROR: Number of words in line " + str(i_line+1) + " differ."]
                                    passed = False
                                    break

                                # Loop through all words of one line
                                for i_word in range(0, len(from_line)):

                                    # Extract next word and strip whitespace and commas
                                    from_word = from_line[i_word].strip().strip(',')
                                    to_word = to_line[i_word].strip().strip(',')

                                    # Assert that words are either both numeric or both non-numeric
                                    from_isfloat = is_float(from_word)
                                    to_isfloat = is_float(to_word)
                                    if from_isfloat != to_isfloat:
                                        diff = ["ERROR: File entries '" + from_word + "' and '" + to_word + "' in line " + str(i_line+1) + ", word " + str(i_word+1) + " differ."]
                                        passed = False
                                        delta = 0.0
                                        max_delta = "Not applicable"
                                        break

                                    # Make actual comparison
                                    # Compare floats
                                    if from_isfloat:
                                        try:
                                            # Only do a relative comparison when the threshold is met.
                                            # This is to prevent large relative differences for very small numbers.
                                            if (abs(float(from_word)) > self.comp_threshold):
                                                delta = abs( (float(from_word) - float(to_word)) / float(from_word) ) * 100
                                                compare_counter += 1
                                            else:
                                                delta = 0.0
                                                ignore_counter += 1

                                            max_delta = max(max_delta, delta)

                                        except ZeroDivisionError:
                                            ignore_counter += 1
                                            continue

                                    # Compare non-floats
                                    else:
                                        delta = 0.0
                                        compare_counter += 1
                                        if from_word != to_word:
                                            diff = ["ERROR: File entries '" + from_word + "' and '" + to_word + "' in line " + str(i_line+1) + ", word " + str(i_word+1) + " differ."]
                                            passed = False
                                            max_delta = "Not applicable"
                                            break

                                    if delta > self.tol_file_percent:
                                        diff = ["ERROR: File entries '" + from_word + "' and '" + to_word + "' in line " + str(i_line+1) + ", word " + str(i_word+1) + " differ."]
                                        passed = False
                                        break

                    except OSError:
                        print("OS error, most likely from missing reference file:", fromfile)
                        print("Current working directory contents:")
                        print(os.listdir("."))
                except OSError:
                    print("OS error, most likely from missing reference file:", fromfile)
                    print("Current working directory contents:")
                    print(os.listdir("."))

                if (diff==[]):
                    passed=True
                else:
                    for line in diff:
                        print(line[:-1])
                    passed=False

                # Other files written by the same run
                for extra_test_file, extra_reference_file, extra_binary in self.extra_files:
                    try:
                        extra_diff = exact_file_diff(extra_reference_file, extra_test_file, extra_binary)
                    except OSError:
                        extra_diff = ["ERROR: Missing file " + extra_reference_file + " or " + extra_test_file + "\n"]
                    for line in extra_diff:
                        print(line[:-1])
                    if extra_diff:
                        passed = False

            else:
                passed = False

            # Report results
            diff_time_stop = datetime.datetime.now()
            diff_time = (diff_time_stop - diff_time_start).microseconds

            print('CPU architecture:    %s'%self.cpu_arch)
            print('Test duration:       %.2f min'%(running_time/60.0))
            print('Diff duration:       %.2f sec'%(diff_time/1e6))
            print('Specified tolerance: ' + str(self.tol_file_percent) + '%')
            print('Specified threshold: ' + str(self.comp_threshold))

            if self.tol_file_percent != 0.0:
                print('Compared entries:    ' + str(compare_counter))
                print('Ignored entries:     ' + str(ignore_counter))
                print('Maximum difference:  ' + str(max_delta) + '%')

            if not passed:
                print(open(self.test_file).readlines())

        print('==================== End Test: %s ====================\n'%self.tag)

        sys.stdout.flush()
        os.chdir(workdir)
        return passed

    def run_opt(self, with_tsan=False, with_asan=False, with_tapetests=False):

        if not self.is_enabled(with_tsan, with_asan, with_tapetests):
            return True

        print('==================== Start Test: %s ===================='%self.tag)
        passed       = True
        exceed_tol   = False
        timed_out    = False
        iter_missing = True
        start_solver = True

        # Adjust the number of iterations in the config file
        self.adjust_opt_iter()

        self.adjust_test_data()

        # Assemble the shell command to run SU2
        logfilename = '%s.log' % os.path.splitext(self.cfg_file)[0]
        shell_command = "%s %s > %s 2>&1" % (self.command.assemble(), self.cfg_file, logfilename)

        # Run SU2
        workdir = os.getcwd()
        os.chdir(self.cfg_dir)
        print(os.getcwd())
        start   = datetime.datetime.now()
        process = subprocess.Popen(shell_command, shell=True)  # This line launches SU2

        # check for timeout
        while process.poll() is None:
            time.sleep(0.1)
            now = datetime.datetime.now()
            running_time = (now - start).seconds
            if running_time > self.timeout:
                try:
                    process.kill()
                    self.command.killall()  # In case of parallel execution
                except AttributeError: # popen.kill apparently fails on some versions of subprocess... the killall command should take care of things!
                    pass
                timed_out = True
                passed    = False

        # Examine the output
        f = open(logfilename,'r')
        output = f.readlines()
        delta_vals = []
        sim_vals = []
        if not timed_out:
            start_solver = False
            for line in output:
                if not start_solver: # Don't bother parsing anything before optimizer starts
                    if line.find('OBJFUN') > -1:
                        start_solver=True
                else:   # Found the OBJFUN line; parse the input
                    raw_data = line.split()
                    try:
                        iter_number = int(raw_data[0])
                        data = raw_data[len(raw_data) - len(self.test_vals):]
                    except ValueError:
                        continue
                    except IndexError:
                        continue

                    if iter_number == self.test_iter:  # Found the iteration number we're checking for
                        iter_missing = False
                        if not len(self.test_vals)==len(data):   # something went wrong... probably bad input
                            print("Error in test_vals!")
                            passed = False
                            break
                        for j in range(len(data)):
                            sim_vals.append( float(data[j]) )
                            delta_vals.append( abs(float(data[j])-self.test_vals[j]) )
                            if delta_vals[j] > self.tol:
                                exceed_tol = True
                                passed     = False
                        break
                    else:
                        iter_missing = True

            if not start_solver:
                passed = False

            if iter_missing:
                passed = False

        # Write the test results
        #for j in output:
        #  print(j)

        if passed:
            print("%s: PASSED"%self.tag)
        else:
            print("%s: FAILED"%self.tag)
            print('Output for the failed case')
            subprocess.call(['cat', logfilename])

        print('execution command: %s' % shell_command)

        if timed_out:
            print('ERROR: Execution timed out. timeout=%d'%self.timeout)

        if exceed_tol:
            print(f'ERROR: Difference between computed input and test_vals exceeded tolerance. TOL={self.tol}')

        if not start_solver:
            print('ERROR: The code was not able to get to the "OBJFUN" section.')

        if iter_missing:
            print('ERROR: The optimizer iteration number %d could not be found.'%self.test_iter)

        print('test_iter=%d' % self.test_iter)

        print_vals(self.test_vals, name="test_vals (stored)")

        print_vals(sim_vals, name="sim_vals (computed)")

        print_vals(delta_vals, name="delta_vals")

        print('test duration: %.2f min'%(running_time/60.0))
        print('==================== End Test: %s ====================\n'%self.tag)

        sys.stdout.flush()
        os.chdir(workdir)
        return passed

    def run_geo(self, with_tsan=False, with_asan=False, with_tapetests=False):

        if not self.is_enabled(with_tsan, with_asan, with_tapetests):
            return True

        print('==================== Start Test: %s ===================='%self.tag)
        passed       = True
        exceed_tol   = False
        timed_out    = False
        start_solver = True
        iter_missing = True

        found_thick  = False
        found_area   = False
        found_twist  = False
        found_chord  = False

        self.adjust_test_data()

        # if root, add flag to mpirun
        self.command.allow_mpi_as_root()

        # Assemble the shell command to run SU2
        logfilename = '%s.log' % os.path.splitext(self.cfg_file)[0]
        shell_command = "%s %s > %s 2>&1" % (self.command.assemble(), self.cfg_file, logfilename)

        # Run SU2
        workdir = os.getcwd()
        os.chdir(self.cfg_dir)
        print(os.getcwd())
        start   = datetime.datetime.now()
        process = subprocess.Popen(shell_command, shell=True)  # This line launches SU2

        # check for timeout
        while process.poll() is None:
            time.sleep(0.1)
            now = datetime.datetime.now()
            running_time = (now - start).seconds
            if running_time > self.timeout:
                try:
                    process.kill()
                    self.command.killall() # In case of parallel execution
                except AttributeError: # popen.kill apparently fails on some versions of subprocess... the killall command should take care of things!
                    pass
                timed_out = True
                passed    = False

        # check for non-zero return code
        process.communicate()
        if process.returncode != 0:
            passed = False

        delta_vals = []
        sim_vals = []

        if not with_tsan and not with_asan: # sanitizer findings result in non-zero return code, no need to examine the output
            # Examine the output
            f = open(logfilename,'r')
            output = f.readlines()
            data = []
            if not timed_out:
                start_solver = False
                for line in output:
                    if not start_solver: # Don't bother parsing anything before SU2_GEO starts
                        if line.find('Station 1') > -1:
                            start_solver=True
                    elif line.find('Station 2') > -1: # jump out of loop if we hit the next station
                        break
                    else:   # Found the lines; parse the input

                        if line.find('Chord') > -1:
                            raw_data = line.replace(",", "").split()
                            data.append(raw_data[1])
                            found_chord = True
                            data.append(raw_data[5])
                            found_radius = True
                            data.append(raw_data[8])
                            found_toc = True
                            data.append(raw_data[10])
                            found_aoa = True

                if found_chord and found_radius and found_toc and found_aoa:  # Found what we're checking for
                    iter_missing = False
                    if not len(self.test_vals)==len(data):   # something went wrong... probably bad input
                        print("Error in test_vals!")
                        passed = False
                    for j in range(len(data)):
                        sim_vals.append( float(data[j]) )
                        delta_vals.append( abs(float(data[j])-self.test_vals[j]) )
                        if delta_vals[j] > self.tol:
                            exceed_tol = True
                            passed = False
                else:
                    iter_missing = True

                if not start_solver:
                    passed = False

                if iter_missing:
                    passed = False

        # Write the test results
        #for j in output:
        #  print(j)

        if passed:
            print("%s: PASSED"%self.tag)
        else:
            print("%s: FAILED"%self.tag)
            print('Output for the failed case')
            subprocess.call(['cat', logfilename])

        print('execution command: %s' % shell_command)

        if timed_out:
            print('ERROR: Execution timed out. timeout=%d'%self.timeout)

        if not with_tsan and not with_asan:
          if exceed_tol:
              print(f'ERROR: Difference between computed input and test_vals exceeded tolerance. TOL={self.tol}')

          if not start_solver:
              print('ERROR: The code was not able to get to the "OBJFUN" section.')

          if iter_missing:
              print('ERROR: The SU2_GEO values could not be found.')

          print_vals(self.test_vals, name="test_vals (stored)")

          print_vals(sim_vals, name="sim_vals (computed)")

          print_vals(delta_vals, name="delta_vals")

        print('test duration: %.2f min'%(running_time/60.0))
        print('==================== End Test: %s ====================\n'%self.tag)

        sys.stdout.flush()
        os.chdir(workdir)
        return passed

    def run_def(self, with_tsan=False, with_asan=False, with_tapetests=False):

        if not self.is_enabled(with_tsan, with_asan, with_tapetests):
            return True

        print('==================== Start Test: %s ===================='%self.tag)
        passed       = True
        exceed_tol   = False
        timed_out    = False
        iter_missing = True
        start_solver = True

        self.adjust_test_data()

        # if root, add flag to mpirun
        self.command.allow_mpi_as_root()

        # Assemble the shell command to run SU2
        logfilename = '%s.log' % os.path.splitext(self.cfg_file)[0]
        shell_command = "%s %s > %s 2>&1" % (self.command.assemble(), self.cfg_file, logfilename)

        # Run SU2
        workdir = os.getcwd()
        os.chdir(self.cfg_dir)
        print(os.getcwd())
        start   = datetime.datetime.now()
        process = subprocess.Popen(shell_command, shell=True)  # This line launches SU2

        # check for timeout
        while process.poll() is None:
            time.sleep(0.1)
            now = datetime.datetime.now()
            running_time = (now - start).seconds
            if running_time > self.timeout:
                try:
                    process.kill()
                    self.command.killall() # In case of parallel execution
                except AttributeError: # popen.kill apparently fails on some versions of subprocess... the killall command should take care of things!
                    pass
                timed_out = True
                passed = False

        # check for non-zero return code
        process.communicate()
        if process.returncode != 0:
            passed = False

        delta_vals = []
        sim_vals = []

        if not with_tsan and not with_asan: # sanitizer findings result in non-zero return code, no need to examine the output
            # Examine the output
            f = open(logfilename,'r')
            output = f.readlines()
            if not timed_out:
                start_solver = False
                for line in output:
                    if not start_solver: # Don't bother parsing anything before -- Volumetric grid deformation ---
                        if line.find('Volumetric grid deformation') > -1:
                            start_solver=True
                    else:   # Found the -- Volumetric grid deformation --- line; parse the input
                        raw_data = line.split()
                        try:
                            iter_number = int(raw_data[0])
                            data        = raw_data[len(raw_data)-1:]    # Take the last column for comparison
                        except ValueError:
                            continue
                        except IndexError:
                            continue

                        if iter_number == self.test_iter:  # Found the iteration number we're checking for
                            iter_missing = False
                            if not len(self.test_vals)==len(data):   # something went wrong... probably bad input
                                print("Error in test_vals!")
                                passed = False
                                break
                            for j in range(len(data)):
                                sim_vals.append( float(data[j]) )
                                delta_vals.append( abs(float(data[j])-self.test_vals[j]) )
                                if delta_vals[j] > self.tol:
                                    exceed_tol = True
                                    passed = False
                            break
                        else:
                            iter_missing = True

                if not start_solver:
                    passed = False

                if iter_missing:
                    passed = False

        # Write the test results
        #for j in output:
        #  print(j)

        if passed:
            print("%s: PASSED"%self.tag)
        else:
            print("%s: FAILED"%self.tag)
            print('Output for the failed case')
            subprocess.call(['cat', logfilename])

        print('execution command: %s' % shell_command)

        if timed_out:
            print('ERROR: Execution timed out. timeout=%d sec'%self.timeout)

        if not with_tsan and not with_asan:
          if exceed_tol:
              print(f'ERROR: Difference between computed input and test_vals exceeded tolerance. TOL={self.tol}')

          if not start_solver:
              print('ERROR: The code was not able to get to the "Begin solver" section.')

          if iter_missing:
              print('ERROR: The iteration number %d could not be found.'%self.test_iter)

          print('test_iter=%d' % self.test_iter)

          print_vals(self.test_vals, name="test_vals (stored)")

          print_vals(sim_vals, name="sim_vals (computed)")

          print_vals(delta_vals, name="delta_vals")

        print('test duration: %.2f min'%(running_time/60.0))
        #print('==================== End Test: %s ====================\n'%self.tag)

        sys.stdout.flush()
        os.chdir(workdir)
        return passed

    def adjust_iter(self, with_tsan=False, with_asan=False):

        # Read the cfg file
        workdir = os.getcwd()
        os.chdir(self.cfg_dir)
        file_in = open(self.cfg_file, 'r')
        lines   = file_in.readlines()
        file_in.close()

        new_iter = self.test_iter + 1

        if with_tsan or with_asan:

          # detect restart
          restart_iter = 0
          for line in lines:
              if line.strip().split("=")[0].strip() == "RESTART_ITER":
                  restart_iter = int(line.strip().split("=")[1].strip())
                  break

          if  new_iter > restart_iter + 2:
            new_iter = restart_iter + 2

        # Rewrite the file with a .autotest extension
        self.cfg_file = "%s.autotest"%self.cfg_file
        file_out = open(self.cfg_file,'w')
        file_out.write('% This file automatically generated by the regression script\n')
        file_out.write('%% Number of iterations changed to %d\n'%(new_iter))
        if (self.multizone or self.new_output) and self.unsteady:
            adjust_string = "TIME_ITER"
        elif self.multizone:
            adjust_string = "OUTER_ITER"
        else:
            adjust_string = "ITER"
        for line in lines:
            key = line.strip().split("=")[0].strip()
            if key == adjust_string:
                file_out.write(adjust_string+"=%d\n"%(new_iter))
            elif self.inner_iter is not None and key == "INNER_ITER":
                file_out.write("INNER_ITER=%d\n"%(self.inner_iter))
            else:
                file_out.write(line)
        file_out.close()
        os.chdir(workdir)

        return

    def adjust_opt_iter(self):

        # Read the cfg file
        workdir = os.getcwd()
        os.chdir(self.cfg_dir)
        file_in = open(self.cfg_file, 'r')
        lines   = file_in.readlines()
        file_in.close()

        # Rewrite the file with a .autotest extension
        self.cfg_file = "%s.autotest"%self.cfg_file
        file_out = open(self.cfg_file,'w')
        file_out.write('% This file automatically generated by the regression script\n')
        file_out.write('%% Number of optimizer iterations changed to %d\n'%(self.test_iter))
        for line in lines:
            if not line.startswith("OPT_ITERATIONS"):
                file_out.write(line)
            else:
                file_out.write("OPT_ITERATIONS= %d\n"%(self.test_iter))
        file_out.close()
        os.chdir(workdir)

        return

    def disable_restart(self):

        # Read the cfg file
        workdir = os.getcwd()
        os.chdir(self.cfg_dir)
        file_in = open(self.cfg_file, 'r')
        lines   = file_in.readlines()
        file_in.close()

        # Rewrite the file with a .autotest extension
        self.cfg_file = "%s.autotest"%self.cfg_file
        file_out = open(self.cfg_file,'w')
        file_out.write('% This file automatically generated by the regression script\n')
        file_out.write('%% Number of optimizer iterations changed to %d\n'%(self.test_iter))
        for line in lines:
            if not line.startswith("RESTART_SOL"):
                file_out.write(line)
            else:
                file_out.write("RESTART_SOL= NO\n")
        file_out.close()
        os.chdir(workdir)

        return

    def is_enabled(self, with_tsan=False, with_asan=False, with_tapetests=False):
        is_enabled_on_arch = self.cpu_arch in self.enabled_on_cpu_arch

        if not is_enabled_on_arch:
            print('Ignoring test "%s" because it is not enabled for the current CPU architecture: %s' % (self.tag, self.cpu_arch))

        # A test case is valid to be continued if neither of the special modes (tsan, asan, tapetests) is active, or if so, the corresponding test case is enabled, too.
        tsan_compatible = not with_tsan or self.enabled_with_tsan
        asan_compatible = not with_asan or self.enabled_with_asan
        tapetests_compatible = not with_tapetests or self.enabled_with_tapetests
        # A case marked enabled_with_regular = False only runs under a sanitizer/tapetests mode,
        # e.g. one added purely to exercise a finding that only a sanitizer catches.
        regular_run = not (with_tsan or with_asan or with_tapetests)
        regular_compatible = not regular_run or self.enabled_with_regular

        if not tsan_compatible:
            print('Ignoring test "%s" because it is not enabled to run with the thread sanitizer.' % self.tag)

        if not tapetests_compatible:
            print('Ignoring test "%s" because it is not enabled to run a test of the tape.' % self.tag)

        if not regular_compatible:
            print('Ignoring test "%s" because it is only enabled to run under a sanitizer.' % self.tag)

        return is_enabled_on_arch and tsan_compatible and asan_compatible and tapetests_compatible and regular_compatible

    def adjust_test_data(self):

        if self.cpu_arch == 'aarch64' or self.cpu_arch == 'arm64':
            if len(self.test_vals_aarch64) != 0:
                self.test_vals = self.test_vals_aarch64

            if len(self.reference_file_aarch64) != 0:
                self.reference_file = self.reference_file_aarch64

            if self.tol_aarch64 != 0:
                self.tol = self.tol_aarch64

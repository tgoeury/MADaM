"""Small helpers shared by the modules: directories, external commands, percentages."""

import os
import subprocess


def create_dir(path):
    """Create a directory (and its parents) if it does not exist.

    Parameters
    ----------
    path : str
        Directory to create. An empty string (current directory) is ignored.
    """
    if path:
        os.makedirs(path, exist_ok=True)


def run_command(cmd, stdout=subprocess.DEVNULL):
    """Run an external command and raise an explicit error if it fails.

    Parameters
    ----------
    cmd : list of str
        Program and arguments (no shell: paths may contain spaces).
    stdout : file object or int, optional
        Destination of the standard output (discarded by default).

    Raises
    ------
    FileNotFoundError
        If the program is not installed (not on the PATH).
    RuntimeError
        If the command returns a non-zero exit code; the message holds its stderr.
    """
    proc = subprocess.run(cmd, stdout=stdout, stderr=subprocess.PIPE, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed ({' '.join(cmd)}):\n{proc.stderr}")


def percent(part, total):
    """Return ``100 * part / total`` rounded to 2 decimals, or 0 if ``total`` is 0."""
    return round(100 * part / total, 2) if total else 0

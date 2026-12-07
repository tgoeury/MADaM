"""Logging to a file and, in verbose mode, to the terminal."""

from time import gmtime, strftime


class Logs:
    """Write timestamped messages to a log file and optionally print them.

    Parameters
    ----------
    path : str
        Log file (messages are appended).
    verbose : bool, optional
        Also print the messages on the standard output.
    """

    def __init__(self, path, verbose=False):
        self.path = path
        self.verbose = verbose

    @staticmethod
    def _timestamp():
        """Return the current UTC time, formatted as ``[YYYY-mm-dd HH:MM:SS]``."""
        return f"[{strftime('%Y-%m-%d %H:%M:%S', gmtime())}]"

    def log(self, title, text):
        """Write a message to the log file, and print it in verbose mode.

        Parameters
        ----------
        title : str
            Category of the message (ex: the pipeline step), upper-cased.
        text : str
            Message.
        """
        if self.verbose:
            print(f"\033[33m[{title.upper()}]\033[39m \033[2m{self._timestamp()}\033[0m {text}")
        line = self._timestamp()
        if title:
            line += " " + title.upper()
        with open(self.path, "a") as handle:
            handle.write(f"{line} - {text}\n")

"""Text progress bar."""

import sys


class ProgressBar:
    """Simple progress bar printed on the standard output.

    Parameters
    ----------
    valmax : int
        Number of steps.
    title : str
        Text printed before the bar.
    maxbar : int, optional
        Width of the bar, in characters.
    enabled : bool, optional
        If False, :meth:`update` prints nothing (non verbose mode).
    """

    def __init__(self, valmax, title, maxbar=30, enabled=True):
        self.valmax = valmax
        self.maxbar = maxbar
        self.title = title
        self.enabled = enabled
        self.val = 0

    def update(self):
        """Advance the bar by one step and redraw it."""
        self.val += 1
        if not self.enabled or self.valmax <= 0:
            return
        perc = round(100 * self.val / self.valmax)
        bar = int(perc / (100 / self.maxbar))
        out = f"\r {self.title} [{'=' * bar}{' ' * (self.maxbar - bar)}] {perc:3d} %"
        if self.val == self.valmax:
            out += "\n"
        sys.stdout.write(out)
        sys.stdout.flush()

"""Diagnostic plots (PDF files, non interactive backend)."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402  (the backend must be set first)


def _save(name):
    """Save the current figure as ``<name>.pdf`` and close it."""
    plt.savefig(f"{name}.pdf")
    plt.close()


def _axes(title):
    """Title and axis labels of the embedding plots."""
    plt.title(title)
    plt.xlabel("Axis 1")
    plt.ylabel("Axis 2")


def plot_tsne(coords, freq, name):
    """Plot the embedded kmers colored by frequency.

    Parameters
    ----------
    coords : numpy.ndarray, shape (n, 2)
        t-SNE coordinates.
    freq : numpy.ndarray, shape (n,)
        Frequencies of the kmers.
    name : str
        Output path, without the ``.pdf`` extension.
    """
    plt.figure()
    plt.scatter(coords[:, 0], coords[:, 1], c=freq, cmap="Spectral")
    _axes("Plot of the variants after t-SNE")
    _save(name)


def plot_tsne_scores(X, scores, name):
    """Plot the embedded kmers colored by their cumulative DBSCAN score.

    Parameters
    ----------
    X : numpy.ndarray, shape (n, 4)
        Columns: id_kmer, frequency, axis 1, axis 2.
    scores : numpy.ndarray, shape (n,)
        Scores (number of DBSCAN runs voting "true sequence").
    name : str
        Output path, without the ``.pdf`` extension.
    """
    plt.figure()
    x, y = X[:, 2:4].T
    plt.scatter(x, y, c=scores, cmap="RdYlGn")
    _axes("Plot of the variants after t-SNE and DBSCAN")
    _save(name)


def plot_score_histogram(scores, conf_int, threshold, name):
    """Histogram of the scores, with Otsu's threshold and its interval.

    Parameters
    ----------
    scores : numpy.ndarray
        Scores rescaled from 0 to 100.
    conf_int : (float, float)
        Scores on both sides of the threshold.
    threshold : float
        Binarization threshold.
    name : str
        Output path, without the ``.pdf`` extension.
    """
    plt.figure()
    plt.yscale("log")
    plt.hist(scores[scores > threshold], color="green")
    plt.hist(scores[scores <= threshold], color="red")
    plt.title("Distribution of true variants probabilities")
    plt.xlabel("DBSCAN cumulative probabilities")
    plt.ylabel("Occurence")
    plt.axvline(x=conf_int[0], color="grey", linestyle=":")
    plt.axvline(x=conf_int[1], color="grey", linestyle=":")
    plt.axvline(x=threshold, color="black")
    _save(name)


def plot_thresholded(X, scores, threshold, name):
    """Plot the embedded kmers: predicted true sequences in green, artefacts in red.

    Parameters
    ----------
    X : numpy.ndarray, shape (n, 4)
        Columns: id_kmer, frequency, axis 1, axis 2.
    scores : numpy.ndarray, shape (n,)
        Scores rescaled from 0 to 100.
    threshold : float
        Binarization threshold.
    name : str
        Output path, without the ``.pdf`` extension.
    """
    plt.figure()
    x, y = X[scores > threshold, 2:4].T
    plt.scatter(x, y, color="green")
    x, y = X[scores <= threshold, 2:4].T
    plt.scatter(x, y, color="red")
    _axes("Plot of the variants after t-SNE and binarization")
    _save(name)

"""DBSCAN clustering of the embedded kmers and Otsu thresholding of the scores."""

import os

import numpy as np
from sklearn.cluster import DBSCAN

from .graphics import plot_score_histogram, plot_thresholded, plot_tsne_scores


def frequency_votes(labels, X, threshold):
    """Binarize DBSCAN clusters on the mean frequency of their kmers.

    Parameters
    ----------
    labels : numpy.ndarray of int
        Cluster of each kmer (DBSCAN labels; the noise, -1, is treated as a
        cluster).
    X : numpy.ndarray
        Kmers, the frequency in column 1.
    threshold : float
        Minimal mean frequency of a true sequences cluster.

    Returns
    -------
    numpy.ndarray of int
        1 for the kmers of the clusters whose mean frequency is >= threshold,
        else 0.
    """
    votes = labels.copy()
    for cluster in set(labels):
        votes[labels == cluster] = 1 * (np.mean(X[labels == cluster, 1]) >= threshold)
    return votes


def otsu(values):
    """Otsu binarization of a list of values.

    The values are sorted in decreasing order and split where the sum of the
    variances of both groups is minimal (first minimum).

    Parameters
    ----------
    values : array-like of float

    Returns
    -------
    (float, float)
        ``(lower, upper)``: the highest value of the low group and the lowest
        value of the high group; the threshold is their mean.
    """
    arr = np.array(sorted(values, reverse=True), dtype=float)
    if len(arr) < 2:
        return (arr[0], arr[0]) if len(arr) else (0.0, 0.0)
    variances = [np.var(arr[:t]) + np.var(arr[t:]) for t in range(1, len(arr))]
    # +1: value N corresponds to the split between the elements N and N+1
    split = variances.index(min(variances)) + 1
    return arr[split], arr[split - 1]


def _load_embedding(conf, tsne_id):
    """Return ``(perplexity, X)`` of a t-SNE.

    X columns: id_kmer, frequency, axis 1, axis 2; rows sorted by id_kmer.
    """
    perp = conf["conn"].execute(
        "SELECT value FROM tSNE_statistics WHERE tSNE_id=? AND key='perplexity'", (tsne_id,)).fetchone()[0]
    X = np.array(conf["conn"].execute(
        """SELECT assign_stats.id_kmer, assign_stats.frequency, tSNE_results.axis1, tSNE_results.axis2
        FROM assign_stats
        INNER JOIN tSNE_results ON assign_stats.id_kmer = tSNE_results.id_sequence
        WHERE tSNE_results.tSNE_id=?
        ORDER BY assign_stats.id_kmer""", (tsne_id,)).fetchall())
    return perp, X


def dbscan_scores(conf, tsne_ids):
    """Score the kmers with DBSCAN on every embedding and every epsilon.

    For each embedding and each epsilon of the configuration, a DBSCAN is
    performed (ignored if it yields a single cluster) and each kmer gets a vote
    if its cluster's mean frequency is >= ``threshold``. The votes are summed
    over all the runs and rescaled from 0 to 100.

    Parameters
    ----------
    conf : dict
        Project configuration.
    tsne_ids : list of int
        Embeddings to use.

    Returns
    -------
    (numpy.ndarray, numpy.ndarray)
        Scores and id_kmer of the kmers (sorted by id_kmer). If all the scores
        are equal, they are all set to 0.
    """
    n_kmers = conf["conn"].execute(
        "SELECT COUNT(id_kmer) FROM assign_stats WHERE project_name=?", (conf["project_name"],)).fetchone()[0]
    scores = np.zeros(n_kmers)
    id_kmers = None

    for tsne_id in tsne_ids:
        perp, X = _load_embedding(conf, tsne_id)
        kept_eps = []
        for eps in conf["eps"]:
            labels = DBSCAN(eps=eps).fit_predict(X[:, 2:4])
            if len(set(labels)) > 1:
                kept_eps.append(eps)
                scores += frequency_votes(labels, X, conf["threshold"])

        if kept_eps:
            conf["logs"].log("DBSCAN", f"DBSCAN: tSNE id {tsne_id} (perp. {perp}), Done ({len(kept_eps)} "
                                       f"iterations). Min/Max eps : {min(kept_eps)}/{max(kept_eps)}")
            plot_tsne_scores(X, scores, os.path.join(
                conf["folder"], f"tSNE_perp{perp}_proba_{conf['project_name']}"))
        else:
            conf["logs"].log("DBSCAN", f"DBSCAN: tSNE id {tsne_id} (perp. {perp}), Done (0 iterations). "
                                       "No clusters found")
        id_kmers = X[:, 0]

    span = max(scores) - min(scores) if len(scores) else 0
    if span > 0:
        scores = (scores - min(scores)) / span * 100
    else:
        conf["logs"].log("DBSCAN", "All the kmers have the same score: none is predicted as valid")
        scores = np.zeros(n_kmers)
    return scores, id_kmers


def threshold_scores(conf, tsne_ids, scores, id_kmers):
    """Binarize the scores with Otsu's method and store the predictions.

    The table ``assign_stats`` gets the score (``proba``) and the prediction
    (``pred``: 1 if the score is above the threshold) of each kmer.

    Parameters
    ----------
    conf : dict
        Project configuration.
    tsne_ids : list of int
        Embeddings (used for the plots).
    scores : numpy.ndarray
        Scores from :func:`dbscan_scores`.
    id_kmers : numpy.ndarray
        Kmers of the scores.
    """
    conf_int = otsu(scores)
    threshold = sum(conf_int) / 2
    conf["logs"].log("DBSCAN", f"proba threshold: {threshold}\nthreshold conf int: {conf_int[0]} - {conf_int[1]}")
    plot_score_histogram(scores, conf_int, threshold,
                         os.path.join(conf["folder"], f"proba_hist_{conf['project_name']}"))

    conf["conn"].executemany(
        "UPDATE assign_stats SET proba=?, pred=? WHERE id_kmer=?",
        ((float(s), int(s > threshold), int(i)) for s, i in zip(scores, id_kmers, strict=True)))
    conf["conn"].commit()

    for tsne_id in tsne_ids:
        perp, X = _load_embedding(conf, tsne_id)
        plot_thresholded(X, scores, threshold, os.path.join(
            conf["folder"], f"tSNE_perp{perp}_thresholded_{conf['project_name']}"))


def cluster(conf):
    """Classify the project's kmers: DBSCAN scores then Otsu thresholding.

    Parameters
    ----------
    conf : dict
        Project configuration.
    """
    conn, logs = conf["conn"], conf["logs"]
    logs.log("DBSCAN", "Clustering")

    conn.execute("UPDATE assign_stats SET pred=-1, proba=-1 WHERE project_name=?", (conf["project_name"],))
    logs.log("DBSCAN", f"Previous predictions deleted for project {conf['project_name']}")

    tsne_ids = sorted({row[0] for row in conn.execute(
        "SELECT tSNE_id FROM tSNE_statistics WHERE project_name=?", (conf["project_name"],))})
    if not tsne_ids:
        logs.log("DBSCAN", "No t-SNE results: run the embedding first")
        conn.commit()
        return

    logs.log("DBSCAN", f"Clustering with threshold {conf['threshold']} and epsilons range "
                       f"{conf['eps'][0]}:{conf['eps'][-1]}")
    scores, id_kmers = dbscan_scores(conf, tsne_ids)
    threshold_scores(conf, tsne_ids, scores, id_kmers)
    logs.log("DBSCAN", "Done")

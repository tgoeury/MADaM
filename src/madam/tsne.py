"""t-SNE embedding of the kmers' features."""

import os

import numpy as np
from joblib import Parallel, delayed
from sklearn.manifold import TSNE

from .graphics import plot_tsne

#: Features used by the t-SNE (columns of the table ``assign_stats``).
TSNE_FEATURES = ("frequency", "sd_byCol", "sd_byRow", "delta_sd_byCol", "delta_sd_byRow")


def _fit_one(X, perplexity, random_state):
    """Fit one t-SNE, return ``(embedding, KL divergence, parameters)``."""
    tsne = TSNE(n_components=2, init="random", perplexity=perplexity,
                early_exaggeration=12, max_iter=1000, random_state=random_state)
    tsne.fit(X)
    return tsne.embedding_, tsne.kl_divergence_, tsne.get_params()


def best_embeddings(X, perplexities, n_rep, seed, n_jobs=1):
    """Run ``n_rep`` t-SNE per perplexity and keep the best of each.

    Parameters
    ----------
    X : numpy.ndarray, shape (n, n_features)
        Features.
    perplexities : list of int
        Perplexity values.
    n_rep : int
        Number of t-SNE per perplexity.
    seed : int
        Seed of the random states of the t-SNE (one per run, so that the
        results do not depend on ``n_jobs``).
    n_jobs : int, optional
        Number of t-SNE run in parallel (processes).

    Returns
    -------
    dict
        ``{perplexity: (embedding, parameters)}``: the embedding of lowest
        Kullback-Leibler divergence (the first one in case of tie).
    """
    tasks = [perp for perp in perplexities for _ in range(n_rep)]
    random_states = np.random.RandomState(seed).randint(2**31 - 1, size=len(tasks))
    fits = Parallel(n_jobs=max(1, n_jobs))(
        delayed(_fit_one)(X, perp, int(state)) for perp, state in zip(tasks, random_states, strict=True))

    best, min_kl = {}, {}
    for perp, (embedding, kl, params) in zip(tasks, fits, strict=True):
        if kl < min_kl.get(perp, 1e5):
            min_kl[perp] = kl
            best[perp] = (embedding, params)
    return best


def embed(conf):
    """Embed the features of the project's kmers with t-SNE.

    For each perplexity of the configuration, ``nb_reps`` t-SNE are run and the
    best one (lowest KL divergence) is stored in the tables ``tSNE_statistics``
    (parameters) and ``tSNE_results`` (coordinates), and plotted. The seed
    (configuration, command line, or random) is written in the logs. The
    previous embeddings of the project are replaced.

    Parameters
    ----------
    conf : dict
        Project configuration.
    """
    conn, project, logs = conf["conn"], conf["project_name"], conf["logs"]
    seed = conf.get("seed")
    if seed is None:
        seed = int(np.random.randint(4e6))
    logs.log("Embedding", f"Performing t-SNE, seed : {seed}")
    logs.log("Embedding", f"deleting previous results for project {project}")
    conn.execute("DELETE FROM tSNE_statistics WHERE project_name=?", (project,))
    conn.execute("DELETE FROM tSNE_results WHERE project_name=?", (project,))

    data = np.array(conn.execute(
        f"""SELECT id_kmer, {', '.join(TSNE_FEATURES)} FROM assign_stats
        WHERE project_name=? ORDER BY id_kmer""", (project,)).fetchall())
    if data.shape[0] == 0:
        logs.log("t-SNE", "No features to embed (run the features extraction first)")
        conn.commit()
        return
    id_kmers, X, freq = data[:, 0], data[:, 1:], data[:, 1]

    perplexities = []
    for perp in conf["perplexities"]:
        if perp >= X.shape[0]:
            logs.log("t-SNE", f"Perplexity {perp} skipped: it must be lower than the number of kmers ({X.shape[0]})")
        else:
            perplexities.append(perp)
            logs.log("t-SNE", f"Performing {conf['n_rep']} t-SNE with perplexity value {perp}")

    best = best_embeddings(X, perplexities, conf["n_rep"], seed, conf.get("n_jobs", 1))
    for perp, (embedding, params) in best.items():
        tsne_id = conn.execute("SELECT MAX(tSNE_id) FROM tSNE_statistics").fetchone()[0]
        tsne_id = 1 if tsne_id is None else tsne_id + 1
        conn.executemany("INSERT INTO tSNE_statistics VALUES (?, ?, ?, ?)",
                         ((tsne_id, project, key, str(value)) for key, value in params.items()))
        conn.executemany("INSERT INTO tSNE_results VALUES (?, ?, ?, ?, ?)",
                         ((tsne_id, project, int(i), float(x), float(y))
                          for i, (x, y) in zip(id_kmers, embedding, strict=True)))
        conn.commit()
        plot_tsne(embedding, freq, os.path.join(conf["folder"], f"{project}_tSNE_perp-{perp}"))

    logs.log("Embedding", "t-SNE done")

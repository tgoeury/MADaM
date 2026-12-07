"""Verbatim copies of the ORIGINAL implementations of the numerical kernels.

They are the reference of the non-regression tests: the optimised code must give
exactly the same results. Do not "fix" or optimise this file.
"""
# pylint: skip-file
# ruff: noqa

import numpy as np


# ---- extract_features.py (original) ----
def getSD(arr, TS):
    new_array = []
    TS_list = [np.array(list(ts)) for ts in TS]
    for i in arr:
        if "".join(i) not in TS:
            bool_res = bool()
            for TS_l in TS_list:
                bool_res += i == TS_l
            new_array.append(bool_res)
    if len(new_array) == 0:
        new_array = [[0,]*TS_list[0].shape[0],] * 2
    if len(new_array) == 1:
        new_array = [new_array, ] * 2
    array   = np.array(new_array)
    res_arr = np.invert(array)*1
    res_col = np.sum(res_arr, axis=0)/res_arr.shape[1]
    res_row = np.sum(res_arr, axis=1)/res_arr.shape[0]
    col_std = np.std(res_col, ddof=1)
    row_std = np.std(res_row, ddof=1)
    col_avr = np.mean(res_col)
    row_avr = np.mean(res_row)
    return (col_std, row_std, col_avr, row_avr)


def computeStats(seq_arr, var_d, max_var):
    u_seq = sorted([[i[0][0], i[0][1], i[1]] for i in var_d.items()], key=lambda X: X[1], reverse=True)
    MFV = [i for i in u_seq[0:max_var]]
    TS = [MFV[0][2]]
    id_kmers = [MFV[0][0]]
    prev = getSD(seq_arr, TS)
    SDc, SDr = [prev[0]], [prev[1]]
    count = [MFV[0][1]]
    dSDr, dSDc = [0], [0]
    mc, mr = [prev[2]], [prev[3]]
    dmc, dmr = [0], [0]
    for seq in MFV[1:]:
        id_kmers.append(seq[0])
        TS.append(seq[2])
        stats = getSD(seq_arr, TS)
        SDc.append(stats[0])
        SDr.append(stats[1])
        count.append(seq[1])
        dSDc.append(SDc[-2]-stats[0])
        dSDr.append(SDr[-2]-stats[1])
        mc.append(stats[2])
        mr.append(stats[3])
        dmc.append(mc[-2] - stats[2])
        dmr.append(mr[-2] - stats[3])
    freq = [i/seq_arr.shape[0] for i in count]
    ret_np = np.transpose(np.array([id_kmers, freq, SDc, SDr, dSDc, dSDr, mc, mr, dmc, dmr]))
    np.nan_to_num(x = ret_np, copy = False , nan = 0)
    return (ret_np)


def sampleFeatures(kmer_rows, max_var):
    """Original per-sample loop of __extractSampleFeatures (without the DB).
    kmer_rows: [(aligned_seq, id_kmer, pos_kmer, n_obs)] in database order."""
    sample_kmers = {}
    for r in kmer_rows:
        if r[2] not in sample_kmers.keys():
            sample_kmers[r[2]] = []
        if len(r[0])>0:
            sample_kmers[r[2]].append([r[0], r[1], r[3]])
    out = []
    for k in sample_kmers.keys():
        res = sample_kmers[k]
        if len(res) == 0: continue
        replicated_seqs, var_d = [], {}
        for i in res:
            var_d[(i[1], i[2])] = i[0]
            for n in range(0, i[2]):
                replicated_seqs.append(i[0])
        mv = min(max_var, len(var_d))
        seq_arr = np.array([list(i) for i in replicated_seqs])
        out.append(computeStats(seq_arr, var_d, mv))
    return out


# ---- markov_filter.py (original) ----
def getMat(seqs):
    col = ["A", "T", "C", "G"]
    mat = np.zeros([4,4])
    for S in seqs:
        S=S.upper()
        for i in range(0, len(S)-1):
            nt1, nt2 = S[i], S[i+1]
            l_col, r_col = col.index(nt1), col.index(nt2)
            mat[l_col, r_col] += 1
    b = np.sum(mat, axis=1)
    with np.errstate(all="ignore"):
        return((mat.transpose()/b).transpose())


# ---- clustering.py (original) ----
def otsu(l):
    l = sorted(l, reverse=True)
    thresholds = []
    for t in range(1, len(l)):
        thresholds.append(np.var([i for i in l[:t]]) + np.var([i for i in l[t:]]))
    T = thresholds.index(min(thresholds)) + 1
    return ((l[T], l[T-1]))

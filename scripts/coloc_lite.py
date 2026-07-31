"""
coloc_lite.py -- pure-Python reimplementation of coloc.abf (Giambartolomei 2014).

No R. Computes the five posterior probabilities PP.H0..PP.H4 that two traits at a
locus share (H4) / have distinct (H3) / single (H1,H2) / no (H0) causal variants,
plus per-SNP posterior of being THE shared causal variant under H4.

Matches coloc::coloc.abf: Wakefield ABFs per SNP, quant traits standardized by an
estimated sdY (so the prior variance W is on a per-SD scale), case/control on the
log-OR scale, combined with priors p1, p2, p12.
"""
import numpy as np
import pandas as pd
from scipy.special import logsumexp


def _estimate_sdY(varbeta, maf, n):
    """coloc's sdY.est: regress 2*n*maf*(1-maf) on 1/varbeta through the origin."""
    oneover = 1.0 / varbeta
    nvx = 2.0 * n * maf * (1.0 - maf)
    cf = np.sum(oneover * nvx) / np.sum(oneover * oneover)   # lm(nvx ~ oneover - 1)
    return np.sqrt(cf)


def _lABF(beta, se, kind, N=None, maf=None, sdY=None, W=None):
    """Per-SNP log approximate Bayes factor (Wakefield)."""
    V = se ** 2
    if W is None:
        W = 0.15 ** 2 if kind == "quant" else 0.2 ** 2
    if kind == "quant":
        if sdY is None:
            if maf is None or N is None:
                raise ValueError("quant trait needs sdY, or both maf and N to estimate it")
            sdY = _estimate_sdY(V, np.asarray(maf, float), float(np.median(np.atleast_1d(N))))
        V = V / sdY ** 2                       # standardize varbeta (z is scale-free)
    z = beta / se
    r = W / (W + V)
    return 0.5 * (np.log(1 - r) + r * z ** 2)


def _logdiff(x, y):
    """log(exp(x) - exp(y)) for x > y, stable."""
    return x + np.log1p(-np.exp(y - x))


def coloc_abf(d1, d2, p1=1e-4, p2=1e-4, p12=1e-6):
    """
    d1, d2: dicts with keys
        snp, beta, se, type ('quant' or 'cc'),
        and for quant: N and maf (or sdY).
    Returns (summary_dict, per_snp_df).
    """
    a = pd.DataFrame({"snp": d1["snp"], "b1": d1["beta"], "s1": d1["se"]})
    b = pd.DataFrame({"snp": d2["snp"], "b2": d2["beta"], "s2": d2["se"]})
    if d1["type"] == "quant":
        a["maf1"] = d1["maf"]; a["N1"] = float(np.median(np.atleast_1d(d1["N"])))
    if d2["type"] == "quant":
        b["maf2"] = d2["maf"]; b["N2"] = float(np.median(np.atleast_1d(d2["N"])))
    m = a.merge(b, on="snp").dropna()
    if len(m) < 2:
        raise ValueError(f"only {len(m)} shared SNPs")

    l1 = _lABF(m["b1"].values, m["s1"].values, d1["type"],
               N=m["N1"].values if "N1" in m else None,
               maf=m["maf1"].values if "maf1" in m else None, sdY=d1.get("sdY"))
    l2 = _lABF(m["b2"].values, m["s2"].values, d2["type"],
               N=m["N2"].values if "N2" in m else None,
               maf=m["maf2"].values if "maf2" in m else None, sdY=d2.get("sdY"))

    ls1, ls2 = logsumexp(l1), logsumexp(l2)
    ls12 = logsumexp(l1 + l2)
    lH0 = 0.0
    lH1 = np.log(p1) + ls1
    lH2 = np.log(p2) + ls2
    lH3 = np.log(p1) + np.log(p2) + _logdiff(ls1 + ls2, ls12)   # distinct causals
    lH4 = np.log(p12) + ls12                                     # shared causal
    allH = np.array([lH0, lH1, lH2, lH3, lH4])
    PP = np.exp(allH - logsumexp(allH))

    per_snp = m[["snp"]].copy()
    per_snp["SNP.PP.H4"] = np.exp((l1 + l2) - logsumexp(l1 + l2))  # P(shared causal | H4)
    summary = {"nsnps": len(m),
               "PP.H0": PP[0], "PP.H1": PP[1], "PP.H2": PP[2],
               "PP.H3": PP[3], "PP.H4": PP[4]}
    return summary, per_snp.sort_values("SNP.PP.H4", ascending=False)

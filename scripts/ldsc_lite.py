"""
ldsc_lite.py  --  pure-Python LD Score Regression (heritability + genetic correlation).

No LDSC install, no conda, no R. Needs only numpy / pandas / scipy.

Implements the same estimator as ldsc.py --h2 / --rg:
  * univariate:  E[chi2_j] = 1 + (N_j/M) * h2 * l_j        -> slope = h2
  * bivariate :  E[z1_j z2_j] = (sqrt(N1 N2)/M) * rho_g * l_j + intercept
                 rg = rho_g / sqrt(h2_1 * h2_2)
with LDSC's two weights (heteroskedasticity 1/Var(.) and overcounting 1/l_w),
applied by iteratively reweighted least squares, and SEs from a delete-a-block
jackknife (200 blocks, LDSC's default).

Inputs are exactly what you already have:
  - munged *.sumstats.gz  (columns SNP, A1, A2, Z, N)
  - eur_w_ld_chr/         (the 1000G EUR LD scores provided for the project)
"""
import glob, gzip, os
import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# Readers
# ---------------------------------------------------------------------------
def read_ldscores(ld_dir):
    """Read eur_w_ld_chr/{1..22}.l2.ldscore.gz -> DataFrame[SNP, L2]; sum M_5_50 -> M."""
    score_files = sorted(glob.glob(os.path.join(ld_dir, "*.l2.ldscore.gz")))
    if not score_files:
        raise FileNotFoundError(f"No *.l2.ldscore.gz under {ld_dir}")
    parts = []
    for f in score_files:
        df = pd.read_csv(f, sep="\t")
        # standard eur_w_ld_chr columns: CHR SNP BP L2 (sometimes CM/MAF too)
        cols = {c.upper(): c for c in df.columns}
        snp_c = cols.get("SNP"); l2_c = cols.get("L2")
        if snp_c is None or l2_c is None:
            raise ValueError(f"{f}: expected SNP and L2 columns, got {list(df.columns)}")
        chr_c = cols.get("CHR"); bp_c = cols.get("BP")
        keep = {snp_c: "SNP", l2_c: "L2"}
        if chr_c: keep[chr_c] = "CHR"
        if bp_c:  keep[bp_c]  = "BP"
        parts.append(df[list(keep)].rename(columns=keep))
    ld = pd.concat(parts, ignore_index=True).dropna(subset=["L2"])

    # M = number of SNPs (MAF>0.05) used to build the scores; LDSC default = sum of *.l2.M_5_50
    m_files = sorted(glob.glob(os.path.join(ld_dir, "*.l2.M_5_50")))
    if m_files:
        M = sum(float(open(f).read().split()[0]) for f in m_files)
    else:  # fall back to *.l2.M
        m_files = sorted(glob.glob(os.path.join(ld_dir, "*.l2.M")))
        M = sum(float(open(f).read().split()[0]) for f in m_files)
    return ld, M


def read_munged(path):
    """Read an LDSC-format munged file -> DataFrame[SNP, Z, N] (+ A1, A2 if present)."""
    df = pd.read_csv(path, sep="\t", compression="gzip" if path.endswith(".gz") else None)
    need = {"SNP", "Z", "N"}
    if not need.issubset(df.columns):
        raise ValueError(f"{path}: munged file must have {need}, got {list(df.columns)}")
    keep = ["SNP", "Z", "N"] + [c for c in ("A1", "A2") if c in df.columns]
    return df[keep].dropna(subset=["SNP", "Z", "N"])


# ---------------------------------------------------------------------------
# Core weighted regression machinery
# ---------------------------------------------------------------------------
def _wls(x, y, w):
    """Weighted least squares of y on [1, x]. Returns (intercept, slope)."""
    X = np.column_stack([np.ones_like(x), x])
    W = w / w.sum()
    XtW = X.T * W
    beta = np.linalg.solve(XtW @ X, XtW @ y)
    return beta[0], beta[1]


def _h2_weights(l_ref, l_w, N, M, h2, intercept=1.0):
    """LDSC weight = heteroskedasticity (1/Var chi2) * overcounting (1/l_w)."""
    l_ref = np.maximum(l_ref, 1.0)
    l_w = np.maximum(l_w, 1.0)
    h2 = min(max(h2, 0.0), 1.0)
    Ec = intercept + (N / M) * h2 * l_ref           # E[chi2]
    het = 1.0 / (2.0 * Ec ** 2)                       # Var(chi2_1) = 2 (E chi2)^2
    return het / l_w


def _estimate_h2_once(chi2, l_ref, l_w, N, M, n_iter=2, chisq_max=None):
    """One IRLS h2 estimate on a (possibly jackknife-subset) of SNPs."""
    if chisq_max is None:
        chisq_max = max(0.001 * np.mean(N), 80.0)
    keep = chi2 <= chisq_max
    c, lr, lw, n = chi2[keep], l_ref[keep], l_w[keep], N[keep]
    x = (n / M) * lr                                  # regressor; slope == h2
    # init: unweighted
    intercept, slope = _wls(x, c, np.ones_like(c))
    for _ in range(n_iter):
        w = _h2_weights(lr, lw, n, M, max(slope, 0.0), intercept=max(intercept, 1.0))
        intercept, slope = _wls(x, c, w)
    return slope, intercept                           # slope = h2, intercept ~ 1


def _block_index(n, n_blocks):
    """Contiguous block id for each of n (genome-position-sorted) SNPs."""
    return np.minimum((np.arange(n) * n_blocks) // n, n_blocks - 1)


def _jackknife_se(values_per_delete):
    """Delete-a-block jackknife SE from the g leave-one-block-out estimates."""
    v = np.asarray(values_per_delete, float)
    g = len(v)
    vbar = v.mean()
    return np.sqrt((g - 1) / g * np.sum((v - vbar) ** 2))


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def ldsc_h2(munged_df, ld, M, n_blocks=200, chisq_max=None):
    """SNP-heritability via LD Score Regression. Returns dict with h2, se, intercept."""
    d = munged_df.merge(ld, on="SNP", how="inner")
    if "BP" in d.columns and "CHR" in d.columns:
        d = d.sort_values(["CHR", "BP"])
    d = d.reset_index(drop=True)
    chi2 = (d["Z"].values ** 2)
    l_ref = d["L2"].values
    N = d["N"].values.astype(float)

    h2, intercept = _estimate_h2_once(chi2, l_ref, l_ref, N, M, chisq_max=chisq_max)

    blocks = _block_index(len(d), n_blocks)
    jk = []
    for b in range(n_blocks):
        m = blocks != b
        if m.sum() < 100:
            continue
        h2_b, _ = _estimate_h2_once(chi2[m], l_ref[m], l_ref[m], N[m], M, chisq_max=chisq_max)
        jk.append(h2_b)
    return {"h2": h2, "h2_se": _jackknife_se(jk), "intercept": intercept,
            "n_snps": int(len(d)), "M": M, "mean_chi2": float(np.mean(chi2))}


def _estimate_gencov_once(z1, z2, l_ref, l_w, N1, N2, M, h2_1, h2_2, n_iter=2):
    x = (np.sqrt(N1 * N2) / M) * l_ref                # slope == rho_g (genetic covariance)
    y = z1 * z2
    intercept, slope = _wls(x, y, np.ones_like(y))
    lr = np.maximum(l_ref, 1.0); lw = np.maximum(l_w, 1.0)
    for _ in range(n_iter):
        var1 = 1.0 + (N1 / M) * max(h2_1, 0.0) * lr
        var2 = 1.0 + (N2 / M) * max(h2_2, 0.0) * lr
        cov = intercept + (np.sqrt(N1 * N2) / M) * slope * lr
        w = 1.0 / ((var1 * var2 + cov ** 2) * lw)     # 1/Var(z1 z2) * 1/l_w
        intercept, slope = _wls(x, y, w)
    return slope, intercept                            # slope = rho_g


def ldsc_rg(munged1, munged2, ld, M, n_blocks=200, chisq_max=None):
    """Genetic correlation via LDSC. Returns dict with rg, se, and the two h2's."""
    h1 = ldsc_h2(munged1, ld, M, n_blocks=n_blocks, chisq_max=chisq_max)
    h2 = ldsc_h2(munged2, ld, M, n_blocks=n_blocks, chisq_max=chisq_max)

    a = munged1.rename(columns={"Z": "Z1", "N": "N1"})[["SNP", "Z1", "N1"]]
    b = munged2.rename(columns={"Z": "Z2", "N": "N2"})[["SNP", "Z2", "N2"]]
    d = a.merge(b, on="SNP").merge(ld, on="SNP", how="inner")
    if "BP" in d.columns and "CHR" in d.columns:
        d = d.sort_values(["CHR", "BP"])
    d = d.reset_index(drop=True)
    z1 = d["Z1"].values; z2 = d["Z2"].values
    N1 = d["N1"].values.astype(float); N2 = d["N2"].values.astype(float)
    l_ref = d["L2"].values

    def rg_from(idx):
        rho_g, _ = _estimate_gencov_once(z1[idx], z2[idx], l_ref[idx], l_ref[idx],
                                         N1[idx], N2[idx], M, h1["h2"], h2["h2"])
        denom = np.sqrt(max(h1["h2"], 1e-12) * max(h2["h2"], 1e-12))
        return rho_g / denom, rho_g

    full = np.ones(len(d), bool)
    rg, rho_g = rg_from(full)

    blocks = _block_index(len(d), n_blocks)
    jk = []
    for bl in range(n_blocks):
        m = blocks != bl
        if m.sum() < 100:
            continue
        jk.append(rg_from(m)[0])
    return {"rg": rg, "rg_se": _jackknife_se(jk), "gencov": rho_g,
            "h2_1": h1["h2"], "h2_2": h2["h2"], "n_snps": int(len(d))}

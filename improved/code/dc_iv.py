"""2SLS with absorbed fixed effects and clustered inference (one endogenous regressor).

Written for Alvarez, Argente, Chow and Van Patten, "Data Centers and Local Economies in the Age of AI: A Shift-Share
Approach", NBER WP 35194, September 2026 revision. The paper states
(Section 4 and Table 1 notes): 2SLS, county and state-by-year fixed effects, standard errors clustered by state,
Anderson-Rubin inference reported alongside. It does not state the small-sample correction or the reference
distribution; both are switches here (see out/choices.tsv).

Functions:
  absorb(M, groups)        residualize the columns of M on several sets of fixed effects (alternating projections)
  iv_fit(...)              2SLS, first stage, clustered errors, first-stage F, Anderson-Rubin p for beta = 0
"""
import numpy as np
from scipy import stats


def absorb(M, groups, tol=1e-12, maxit=10000):
    """Residualize each column of M (n x k) on the fixed effects given by `groups`, a list of integer code arrays.

    One set of effects is a plain within transformation; two or more use alternating projections
    (the method of reghdfe and pyfixest), iterated until the largest change is below tol.
    """
    M = np.asarray(M, dtype=float).copy()
    if M.ndim == 1:
        M = M[:, None]
    if not groups:
        return M
    codes = [np.unique(np.asarray(g), return_inverse=True)[1] for g in groups]
    counts = [np.bincount(c) for c in codes]

    def demean(X, c, n):
        out = X.copy()
        for j in range(X.shape[1]):
            means = np.bincount(c, weights=X[:, j]) / n
            out[:, j] -= means[c]
        return out

    if len(codes) == 1:
        return demean(M, codes[0], counts[0])
    for _ in range(maxit):
        old = M.copy()
        for c, n in zip(codes, counts):
            M = demean(M, c, n)
        if np.max(np.abs(M - old)) < tol * max(1.0, np.max(np.abs(old))):
            break
    else:
        raise RuntimeError("absorb: alternating projections did not converge")
    return M


def _cluster_meat(scores, cl):
    """Sum over clusters of the outer product of the within-cluster sums of scores (n x k)."""
    codes = np.unique(cl, return_inverse=True)[1]
    k = scores.shape[1]
    S = np.zeros((codes.max() + 1, k))
    for j in range(k):
        S[:, j] = np.bincount(codes, weights=scores[:, j])
    return S.T @ S, codes.max() + 1


def _ols_cluster(y, X, cl, k_extra, ssc):
    """OLS of y on X (already residualized) with cluster-robust variance."""
    XtX_inv = np.linalg.pinv(X.T @ X)
    b = XtX_inv @ X.T @ y
    e = y - X @ b
    meat, G = _cluster_meat(X * e[:, None], cl)
    n, k = X.shape
    c = _ssc(n, k + k_extra, G, ssc)
    V = c * XtX_inv @ meat @ XtX_inv
    return b, V, G


def _ssc(n, k, G, ssc):
    if ssc == "stata":       # G/(G-1) * (N-1)/(N-K), as in Stata's regress, cluster() and reghdfe
        return G / (G - 1) * (n - 1) / (n - k)
    if ssc == "G":           # G/(G-1) only
        return G / (G - 1)
    if ssc == "none":
        return 1.0
    raise ValueError(ssc)


def iv_fit(y, d, Z, cluster, fe=(), W=None, ssc="stata", ref="t", fe_nested=True, tol=1e-12):
    """2SLS of y on d instrumented by Z (n x m), with controls W (n x p), absorbed effects `fe`, clusters `cluster`.

    ssc: small-sample correction, "stata" (default), "G" or "none".
    ref: reference distribution for p-values, "t" (t with G - 1 degrees of freedom for the coefficient,
         F(m, G - 1) for the Wald and AR tests) or "normal" (normal and chi-square).
    fe_nested: True when every set of absorbed effects is nested in the clusters (county and state-by-year
         effects within state clusters; state effects within state clusters): their parameters are then not
         counted in K, as reghdfe does. False counts them.
    Returns a dict.
    """
    y = np.asarray(y, float)
    d = np.asarray(d, float)
    Z = np.asarray(Z, float)
    if Z.ndim == 1:
        Z = Z[:, None]
    cl = np.asarray(cluster)
    n = len(y)
    m = Z.shape[1]
    blocks = [y[:, None], d[:, None], Z]
    p = 0
    if W is not None:
        W = np.asarray(W, float)
        if W.ndim == 1:
            W = W[:, None]
        p = W.shape[1]
        blocks.append(W)
    M = absorb(np.hstack(blocks), list(fe), tol=tol)
    k_fe = 0
    if fe and not fe_nested:
        k_fe = sum(len(np.unique(g)) for g in fe) - (len(fe) - 1)
    if p:
        Wt = M[:, 2 + m:]
        coef = np.linalg.lstsq(Wt, M[:, :2 + m], rcond=None)[0]
        M = M[:, :2 + m] - Wt @ coef
    yt, dt, Zt = M[:, 0], M[:, 1], M[:, 2:2 + m]

    # first stage
    pi, Vpi, G = _ols_cluster(dt, Zt, cl, p + k_fe, ssc)
    wald_fs = float(pi @ np.linalg.pinv(Vpi) @ pi)
    F_fs = wald_fs / m

    # 2SLS
    dhat = Zt @ pi
    beta = float(dhat @ yt / (dhat @ dt))
    e = yt - beta * dt
    meat, G = _cluster_meat((dhat * e)[:, None], cl)
    c = _ssc(n, 1 + p + k_fe, G, ssc)
    V = c * meat[0, 0] / (dhat @ dhat) ** 2
    se = float(np.sqrt(V))
    tstat = beta / se
    if ref == "t":
        pval = 2 * stats.t.sf(abs(tstat), G - 1)
    else:
        pval = 2 * stats.norm.sf(abs(tstat))

    # Anderson-Rubin test of beta = 0: reduced form of y on Z, joint clustered Wald test
    rf, Vrf, _ = _ols_cluster(yt, Zt, cl, p + k_fe, ssc)
    wald_ar = float(rf @ np.linalg.pinv(Vrf) @ rf)
    if ref == "t":
        p_ar = stats.f.sf(wald_ar / m, m, G - 1)
        p_fs = stats.f.sf(F_fs, m, G - 1)
    else:
        p_ar = stats.chi2.sf(wald_ar, m)
        p_fs = stats.chi2.sf(wald_fs, m)

    # OLS of y on d with the same effects and controls, for comparison (Appendix D of the paper)
    b_ols, V_ols, _ = _ols_cluster(yt, dt[:, None], cl, p + k_fe, ssc)

    return dict(beta=beta, se=se, t=tstat, p=pval, p_ar=p_ar, first_stage=pi, first_stage_se=np.sqrt(np.diag(Vpi)),
                first_stage_F=F_fs, first_stage_p=p_fs, reduced_form=rf, ols=float(b_ols[0]),
                ols_se=float(np.sqrt(V_ols[0, 0])), n=n, clusters=G, ssc=ssc, ref=ref)

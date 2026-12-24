"""The committed curve table reproduces a boosting machine's own predictions, exactly.

`quadrant/model.py` treats `model/curves.csv` as the fitted model rather than as a picture of
it, and that only holds if the lookup here is the lookup `interpret` does. This test fits a
fresh `ExplainableBoostingClassifier`, exports its curves the way `s1_spine.py` exports them,
reconstructs them through `quadrant.model.Curve`, and requires every per-term contribution to
equal `interpret`'s own `eval_terms` exactly, and the summed prediction to match the model's
`decision_function` to floating-point round-off (the two differ only in the order the 224
numbers are added).

It also records the one thing that is NOT recoverable: the exported table carries no intercept,
and the intercept is not the base-rate logit, so the tool reports a library rank rather than a
probability.

    python3 -m pytest tool/tests/test_reconstruction.py      (needs interpret-core)
    python3 tool/tests/test_reconstruction.py                (same, without pytest)
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from quadrant.model import Curve  # noqa: E402


def _fit_and_export(n=3000, k=8, seed=0):
    from interpret.glassbox import ExplainableBoostingClassifier
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, k))
    X[:, 3] = rng.integers(0, 4, n)
    logit = 1.2 * X[:, 0] - 0.8 * np.abs(X[:, 1]) + 0.5 * X[:, 3] - 2.4
    y = (rng.random(n) < 1 / (1 + np.exp(-logit))).astype(int)
    names = [f"f{i}" for i in range(k)]
    ebm = ExplainableBoostingClassifier(random_state=0, n_jobs=1, interactions=0,
                                        outer_bags=8, feature_names=names)
    ebm.fit(X, y)
    ex = ebm.explain_global()
    curves = {}
    for j, nm in enumerate(ebm.term_names_):
        dd = ex.data(j)
        if dd is None or dd.get("type") != "univariate":
            continue
        xs, ys = dd.get("names", []), dd.get("scores", [])
        curves[nm] = Curve(nm, np.asarray(xs[:len(ys)], float), np.asarray(ys, float))
    return ebm, X, y, names, curves


def test_curves_reproduce_the_decision_function():
    ebm, X, y, names, curves = _fit_and_export()
    rng = np.random.default_rng(7)
    Xq = rng.normal(size=(400, len(names)))
    Xq[:, 3] = rng.integers(0, 4, 400)
    intercept = float(np.atleast_1d(ebm.intercept_)[0])
    mine = np.array([
        intercept + sum(curves[nm].contribution(Xq[r, j]) for j, nm in enumerate(names))
        for r in range(len(Xq))])
    err = float(np.abs(mine - ebm.decision_function(Xq)).max())
    print(f"max |reconstruction - decision_function| = {err:.3e}")
    assert err < 1e-12, err


def test_every_term_contribution_is_exact():
    """The lookup itself, term by term, against interpret's own per-term evaluation."""
    ebm, X, y, names, curves = _fit_and_export()
    rng = np.random.default_rng(11)
    Xq = rng.normal(size=(300, len(names)))
    Xq[:, 3] = rng.integers(0, 4, 300)
    theirs = np.asarray(ebm.eval_terms(Xq))
    mine = np.array([[curves[nm].contribution(Xq[r, j]) for j, nm in enumerate(names)]
                     for r in range(len(Xq))])
    worst = float(np.abs(mine - theirs).max())
    print(f"max per-term difference against eval_terms = {worst:.3e}")
    assert worst == 0.0, worst


def test_the_intercept_is_not_the_base_rate_logit():
    """Why the tool reports a rank and not a probability — stated as a test, not a footnote."""
    ebm, X, y, names, curves = _fit_and_export()
    intercept = float(np.atleast_1d(ebm.intercept_)[0])
    base_logit = float(np.log(y.mean() / (1 - y.mean())))
    print(f"intercept_ = {intercept:.6f}, logit(base rate) = {base_logit:.6f}")
    assert abs(intercept - base_logit) > 0.1, (intercept, base_logit)


def test_term_contributions_are_centred_on_the_training_data():
    ebm, X, y, names, curves = _fit_and_export()
    total = np.array([sum(curves[nm].contribution(X[r, j]) for j, nm in enumerate(names))
                      for r in range(len(X))])
    print(f"mean summed contribution over training rows = {total.mean():.8f}")
    assert abs(float(total.mean())) < 1e-6


if __name__ == "__main__":
    test_curves_reproduce_the_decision_function()
    test_every_term_contribution_is_exact()
    test_the_intercept_is_not_the_base_rate_logit()
    test_term_contributions_are_centred_on_the_training_data()
    print("all four pass")

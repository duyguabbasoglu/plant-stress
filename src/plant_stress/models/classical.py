"""Classical classifiers that are not available in scikit-learn.

The canonical model grid (L2 logistic regression, linear SVM, RBF SVM, PLS-DA,
PCA+LDA; three settings each) is built in :func:`plant_stress.evaluation.protocols.build_pipeline`.
With ~240 acquisition-level observations and ~200 collinear bands, regularised
linear and latent-variable models are the appropriate first choice.
"""

from __future__ import annotations

import numpy as np
from sklearn.base import BaseEstimator, ClassifierMixin
from sklearn.cross_decomposition import PLSRegression
from sklearn.preprocessing import LabelBinarizer
from sklearn.utils.validation import check_is_fitted


class PLSDA(BaseEstimator, ClassifierMixin):
    """Partial Least Squares Discriminant Analysis.

    Y is one-hot encoded and modelled by PLS regression; the predicted class is
    the arg-max of the regression output. ``predict_proba`` applies a softmax to
    the raw outputs, which is a monotone calibration sufficient for ranking
    metrics such as AUROC but not a calibrated probability.
    """

    def __init__(self, n_components: int = 10, scale: bool = False):
        self.n_components = n_components
        self.scale = scale

    def fit(self, X, y):
        X = np.asarray(X, dtype=np.float64)
        self.lb_ = LabelBinarizer()
        Y = self.lb_.fit_transform(y)
        if Y.shape[1] == 1:  # binary -> two columns for a symmetric argmax
            Y = np.hstack([1 - Y, Y])
        self.classes_ = self.lb_.classes_
        n_comp = int(min(self.n_components, X.shape[0] - 1, X.shape[1]))
        n_comp = max(n_comp, 1)
        self.pls_ = PLSRegression(n_components=n_comp, scale=self.scale)
        self.pls_.fit(X, Y)
        return self

    def decision_function(self, X):
        check_is_fitted(self, "pls_")
        return self.pls_.predict(np.asarray(X, dtype=np.float64))

    def predict(self, X):
        return self.classes_[np.argmax(self.decision_function(X), axis=1)]

    def predict_proba(self, X):
        d = self.decision_function(X)
        d = d - d.max(axis=1, keepdims=True)
        e = np.exp(d)
        return e / e.sum(axis=1, keepdims=True)

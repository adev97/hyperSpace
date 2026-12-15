"""Trial statistics shared by both paradigms."""
import numpy as np


def mean_sem(values):
    return values.mean(axis=1), values.std(axis=1, ddof=1) / np.sqrt(values.shape[1])

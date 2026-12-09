"""Shared helpers for stages 03-05: number formatting, figures, tables and descriptive AUCs."""
import math
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from .clinvar_io import ROOT

BLUE = '#225c85'
ORANGE = '#ab451a'
SLATE = '#65758a'
GREEN = '#3f7d4e'
CLASS_COLORS = {0: BLUE, 1: ORANGE}
CLASS_NAMES = {0: 'Benign', 1: 'Patojenik'}


def style():
    sns.set_theme(style='whitegrid', palette=[BLUE, ORANGE, SLATE, GREEN], font='DejaVu Sans', font_scale=.93)
    plt.rcParams.update({'svg.fonttype': 'none', 'axes.spines.top': False, 'axes.spines.right': False})


def fmt(n):
    """Turkish thousands separator, as in the earlier reports."""
    if n is None or (isinstance(n, float) and math.isnan(n)):
        return '—'
    if isinstance(n, float) and not n.is_integer():
        return f'{n:,.3f}'.replace(',', 'X').replace('.', ',').replace('X', '.')
    return f'{int(n):,}'.replace(',', '.')


def pct(n, d, digits=2):
    if not d:
        return '—'
    return f'%{100 * n / d:.{digits}f}'.replace('.', ',')


def dec(x, digits=3):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return '—'
    return f'{x:.{digits}f}'.replace('.', ',')


def save_figure(fig, folder, name, registry, title, note):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    fig.suptitle(title, fontweight='bold', fontsize=14, x=.02, ha='left')
    try:
        fig.tight_layout(rect=(0, 0, 1, 0.95))
    except (ValueError, RuntimeError):
        pass
    for ext in ('png', 'svg'):
        fig.savefig(folder/f'{name}.{ext}', dpi=200, facecolor='white', bbox_inches='tight')
    plt.close(fig)
    registry[name] = dict(title=title, note=note)


def write_table(frame, folder, name):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    frame.to_csv(folder/f'{name}.csv', index=False)
    return frame


def rel(path, start):
    return Path(path).relative_to(ROOT).as_posix() if start is None else \
        Path(*(['..'] * len(Path(start).relative_to(ROOT).parts))).joinpath(Path(path).relative_to(ROOT)).as_posix()


def roc_auc(scores, labels):
    """Mann-Whitney ROC-AUC with average ranks for ties; NaN rows are dropped."""
    s = np.asarray(scores, dtype=float)
    y = np.asarray(labels, dtype=int)
    keep = ~np.isnan(s)
    s, y = s[keep], y[keep]
    pos, neg = int(y.sum()), int(len(y) - y.sum())
    if pos == 0 or neg == 0:
        return float('nan')
    ranks = pd.Series(s).rank(method='average').to_numpy()
    return float((ranks[y == 1].sum() - pos * (pos + 1) / 2) / (pos * neg))


def average_precision(scores, labels):
    """Step-wise PR-AUC (average precision), ties broken by grouping equal scores."""
    s = np.asarray(scores, dtype=float)
    y = np.asarray(labels, dtype=int)
    keep = ~np.isnan(s)
    s, y = s[keep], y[keep]
    pos = int(y.sum())
    if pos == 0 or pos == len(y):
        return float('nan')
    order = np.argsort(-s, kind='mergesort')
    s, y = s[order], y[order]
    distinct = np.r_[np.where(np.diff(s))[0], len(s) - 1]
    tp = np.cumsum(y)[distinct]
    fp = (distinct + 1) - tp
    precision = tp / (tp + fp)
    recall = tp / pos
    previous = np.r_[0, recall[:-1]]
    return float(np.sum((recall - previous) * precision))

import sys
import os
import glob
import numpy as np
import scipy.io as sio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# Register authentic Times New Roman if provided in scratch/fonts
FONT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fonts')
if os.path.isdir(FONT_DIR):
    for ttf in glob.glob(os.path.join(FONT_DIR, '*.ttf')):
        font_manager.fontManager.addfont(ttf)

B = sys.argv[1]
OUT = sys.argv[2]

plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'TeX Gyre Termes', 'Liberation Serif', 'DejaVu Serif'],
    'mathtext.fontset': 'stix',
    'font.size': 8,
    'axes.linewidth': 0.6,
    'axes.edgecolor': '#444444',
    'xtick.color': '#333333',
    'ytick.color': '#333333',
    'xtick.labelsize': 7.5,
    'ytick.labelsize': 7.5,
    'xtick.major.width': 0.6,
    'ytick.major.width': 0.6,
    'xtick.major.size': 2.5,
    'ytick.major.size': 2.5,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'legend.frameon': False,
})

# Colorblind-safe & print-friendly colors + distinct B&W line styles & sparse markers
CAT = ['#1b62b8', '#d9531e', '#138a5e', '#c98a00']
REG = ['#3b4a5c', '#8796a8', '#cfd6de']  # R^F, R^B, R^I: dark -> light (even grayscale ramp)
INK = '#1f1f1f'

# Top-row styles for pi^f, pi^c, pi^d
PI_STYLES = [
    dict(color=CAT[0], lw=1.15, ls='-',                       marker='o', ms=3.1, mfc=CAT[0],  mec='white', mew=0.45, markevery=(5, 28)),
    dict(color=CAT[1], lw=1.15, ls=(0, (5.5, 1.5, 1.2, 1.5)), marker='s', ms=3.0, mfc=CAT[1],  mec='white', mew=0.45, markevery=(23, 28)),
    dict(color=CAT[2], lw=1.15, ls='-',                       marker='^', ms=3.5, mfc='white', mec=CAT[2],  mew=0.80, markevery=(14, 28)),
]

# Bottom-row styles for kappa_1..4
KAPPA_STYLES = [
    dict(color=CAT[0], lw=1.05, ls='-',                    marker='o', ms=2.9, mfc=CAT[0],  mec='white', mew=0.40, markevery=(8, 28)),
    dict(color=CAT[1], lw=1.05, ls=(0, (4.5, 1.8)),        marker='s', ms=2.8, mfc=CAT[1],  mec='white', mew=0.40, markevery=(16, 28)),
    dict(color=CAT[2], lw=1.05, ls=(0, (5.0, 1.4, 1.2, 1.4)), marker='^', ms=3.3, mfc='white', mec=CAT[2],  mew=0.75, markevery=(24, 28)),
    dict(color=CAT[3], lw=1.05, ls=(0, (1.4, 1.4)),        marker='D', ms=2.6, mfc=CAT[3],  mec='white', mew=0.40, markevery=(4, 28)),
]


def runs(p):
    out = []
    for f in sorted(glob.glob(os.path.join(B, f'RACE_{p}_M*_D*_*.mat'))):
        m = sio.loadmat(f, squeeze_me=True, struct_as_record=False)['metric']
        out.append(dict(
            T=np.atleast_2d(m.trace),
            K=np.atleast_2d(m.kappa),
            igd=float(np.atleast_1d(m.IGDp)[-1]),
        ))
    return out


def ma(y, w):
    if w <= 1:
        return y
    k = np.ones(w) / w
    yp = np.pad(y, (w // 2, w - 1 - w // 2), mode='edge')
    return np.convolve(yp, k, 'valid')


P = ['LIRCMOP7', 'MW11', 'DASCMOP7', 'DC2_DTLZ3']
fig, ax = plt.subplots(3, 4, figsize=(7.0, 3.80), sharex=True)

for j, p in enumerate(P):
    R = runs(p)
    n = min(r['T'].shape[0] for r in R)
    M = np.stack([r['T'][:n] for r in R]).mean(0)
    FE = M[:, 0] / 1e4

    # Row 0: behavior probabilities + rho_t + sigma_t
    a = ax[0, j]
    for idx, c in enumerate([1, 2, 3]):
        a.plot(FE, ma(M[:, c], 5), solid_capstyle='round', zorder=3 + idx, **PI_STYLES[idx])
    a.plot(FE, M[:, 14], color=INK, lw=0.95, ls=(0, (4.0, 2.0)), zorder=2.5)
    a.plot(FE, ma(M[:, 15], 5), color=INK, lw=0.95, ls=(0, (1.1, 1.5)), zorder=2.4)
    a.set_ylim(0, 1.04)
    a.set_yticks([0, 0.5, 1])
    a.set_title('(%s) %s' % ('abcd'[j], p.replace('_', '-')), fontsize=8.5, pad=3)

    # Row 1: region sizes (stacked area)
    a = ax[1, j]
    a.stackplot(FE, M[:, 4], M[:, 5], M[:, 6], colors=REG, edgecolor='white', linewidth=0.55)
    a.set_ylim(0, 100)
    a.set_yticks([0, 50, 100])

    # Row 2: constraint criticalities in median-IGD+ run
    igd = np.array([r['igd'] for r in R])
    v = np.where(np.isnan(igd), np.inf, igd)
    k = int(np.argmin(np.abs(v - np.median(v[np.isfinite(v)]))))
    K = R[k]['K']
    L = K.shape[1] - 1
    a = ax[2, j]
    h = []
    if L <= 4:
        for l in range(L):
            line = a.plot(K[:, 0] / 1e4, ma(K[:, l + 1], 3),
                          label=r'$\kappa_{%d}$' % (l + 1), zorder=3 + l, **KAPPA_STYLES[l])[0]
            h.append(line)
    else:
        order = np.argsort(-K[:, 1:].mean(0))
        top = sorted(order[:3])
        rest = sorted(order[3:])
        for i, l in enumerate(top):
            line = a.plot(K[:, 0] / 1e4, ma(K[:, l + 1], 3),
                          label=r'$\kappa_{%d}$' % (l + 1), zorder=3 + i, **KAPPA_STYLES[i])[0]
            h.append(line)
        for l in rest:
            a.plot(K[:, 0] / 1e4, ma(K[:, l + 1], 3), color='#9a9a95', lw=0.75, ls='-', zorder=2.2)
        lbl = (r'$\kappa_{%d}$--$\kappa_{%d}$' % (rest[0] + 1, rest[-1] + 1)
               if rest == list(range(rest[0], rest[-1] + 1)) else 'others')
        # Use en-dash character for Matplotlib mathtext/text
        lbl = (r'$\kappa_{%d}$' % (rest[0] + 1) + '\u2013' + r'$\kappa_{%d}$' % (rest[-1] + 1)
               if rest == list(range(rest[0], rest[-1] + 1)) else 'others')
        h.append(Line2D([], [], color='#9a9a95', lw=0.8, ls='-', label=lbl))

    a.set_ylim(0, 1.32)
    a.set_yticks([0, 0.5, 1])
    ncol_sub = len(h) if len(h) <= 3 else 2
    if len(h) == 4:
        # Check compact single-row legend first with tighter spacing
        a.legend(handles=h, loc='upper center', ncol=4, fontsize=6.6,
                 handlelength=1.45, columnspacing=0.45, handletextpad=0.22,
                 borderaxespad=0.1, borderpad=0.15)
    else:
        a.legend(handles=h, loc='upper center', ncol=len(h), fontsize=7.0,
                 handlelength=1.8, columnspacing=0.65, handletextpad=0.3,
                 borderaxespad=0.1, borderpad=0.15)
    a.set_xlabel(r'FE ($\times 10^{4}$)', fontsize=8, labelpad=1.5)

for a in ax.flat:
    a.set_xlim(0, 10)
    a.set_xticks([0, 2.5, 5, 7.5, 10])
    a.set_xticklabels(['0', '2.5', '5', '7.5', '10'])
    for s in ['top', 'right']:
        a.spines[s].set_visible(False)
    a.grid(axis='y', color='#e2e2de', lw=0.5)
    a.set_axisbelow(True)

for i in range(3):
    for j in range(1, 4):
        ax[i, j].tick_params(labelleft=False)

ax[0, 0].set_ylabel('Probability', fontsize=8)
ax[1, 0].set_ylabel('Region size', fontsize=8)
ax[2, 0].set_ylabel(r'Criticality $\kappa_l$', fontsize=8)

hd = [
    Line2D([], [], label=r'$\pi^{f}_t$', **{k: v for k, v in PI_STYLES[0].items() if k != 'markevery'}),
    Line2D([], [], label=r'$\pi^{c}_t$', **{k: v for k, v in PI_STYLES[1].items() if k != 'markevery'}),
    Line2D([], [], label=r'$\pi^{d}_t$', **{k: v for k, v in PI_STYLES[2].items() if k != 'markevery'}),
    Line2D([], [], color=INK, lw=0.95, ls=(0, (4.0, 2.0)), label=r'$\rho_t$'),
    Line2D([], [], color=INK, lw=0.95, ls=(0, (1.1, 1.5)), label=r'$\sigma_t$'),
    Patch(facecolor=REG[0], edgecolor='#3b4a5c', lw=0.4, label=r'$\mathcal{R}^{F}$'),
    Patch(facecolor=REG[1], edgecolor='#7a8899', lw=0.4, label=r'$\mathcal{R}^{B}$'),
    Patch(facecolor=REG[2], edgecolor='#8c939b', lw=0.4, label=r'$\mathcal{R}^{I}$'),
]
fig.legend(handles=hd, loc='upper center', ncol=8, fontsize=8,
           handlelength=2.0, columnspacing=1.0, handletextpad=0.35,
           bbox_to_anchor=(0.5, 1.005))
fig.tight_layout(pad=0.3, h_pad=0.5, w_pad=0.55, rect=(0, 0, 1, 0.935))

fig.savefig(OUT + '.eps', format='eps')
fig.savefig(OUT + '.pdf', format='pdf')
fig.savefig(OUT + '_preview_color.png', dpi=300)

# Also save grayscale preview directly via PIL for immediate inspection
from PIL import Image
Image.open(OUT + '_preview_color.png').convert('L').save(OUT + '_preview_gray.png')
print('Saved:', OUT + '.eps', OUT + '.pdf')

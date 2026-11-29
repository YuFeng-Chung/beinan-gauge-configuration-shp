"""Shared style for RGNS V5 figures (zh / en).
Usage: python fig01_study_area.py ; RGNS_LANG=en python figs_main.py  (outputs to ./out, 600 dpi PNG + PDF)
Needs: matplotlib, pandas, numpy, rasterio, pyshp, pyproj, geopandas (Fig. 1 inset), Noto Sans CJK TC font for zh."""
import os, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

LANG = os.environ.get('RGNS_LANG', 'zh')
ZH = LANG == 'zh'
DPI = 600
HERE = os.path.dirname(os.path.abspath(__file__))
# project root = <題目資料夾>; this file lives in analysis/report/v5_figs/
ROOT = os.environ.get('RGNS_ROOT') or (os.path.abspath(os.path.join(HERE, '..', '..', '..')) + '/')
if not os.path.isdir(ROOT + 'RawData'):
    ROOT = '/mnt/user-data/uploads/00Call4Paper/2026/1-2測站不足/'
RAW = ROOT + 'RawData/RawData(claude整理)/'
AN = ROOT + 'analysis/'
OUT = os.path.join(HERE, 'out') + '/'
os.makedirs(OUT, exist_ok=True)

_CJK_FONT = 'Noto Sans CJK TC'
if ZH:
    _avail = {f.name for f in fm.fontManager.ttflist}
    for _cand in ('Noto Sans CJK TC', 'Hiragino Sans TC', 'PingFang HK', 'Heiti TC', 'STHeiti', 'Arial Unicode MS'):
        if _cand in _avail:
            _CJK_FONT = _cand
            break

plt.rcParams.update({
    'font.family': [_CJK_FONT, 'DejaVu Sans'] if ZH else ['DejaVu Sans'],
    'font.size': 8, 'axes.titlesize': 8.5, 'axes.labelsize': 8,
    'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5, 'legend.fontsize': 7.5,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.major.size': 3, 'ytick.major.size': 3,
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.titleweight': 'normal', 'axes.titlelocation': 'left',
    'savefig.bbox': 'tight', 'savefig.pad_inches': 0.03,
    'figure.facecolor': 'white', 'savefig.facecolor': 'white',
    'axes.unicode_minus': False, 'pdf.fonttype': 42,
})

INK = '#222222'; GRID = '#e6e6e6'; MUTED = '#777777'
# four configuration groups (colour-blind-safe, Okabe–Ito)
GROUPS = ['兩站都在', '缺向陽', '缺霧鹿', '兩站都缺']
GCOL = {'兩站都在': '#009E73', '缺向陽': '#0072B2', '缺霧鹿': '#D55E00', '兩站都缺': '#CC79A7'}
GLAB_ZH = {'兩站都在': '兩站皆保留', '缺向陽': '缺向陽', '缺霧鹿': '缺霧鹿', '兩站都缺': '兩站皆缺'}
GLAB_EN = {'兩站都在': 'Both retained', '缺向陽': 'Xiangyang removed', '缺霧鹿': 'Wulu removed', '兩站都缺': 'Both removed'}
def glab(g): return GLAB_ZH[g] if ZH else GLAB_EN[g]
METHODS = ['最近站', 'IDW', 'Kriging', 'CAI']
MCOL = {'最近站': '#222222', 'IDW': '#56B4E9', 'Kriging': '#E69F00', 'CAI': '#009E73'}
def mlab(m):
    if ZH: return {'最近站': '最近站', 'IDW': 'IDW', 'Kriging': '克利金', 'CAI': 'CAI'}[m]
    return {'最近站': 'Nearest', 'IDW': 'IDW', 'Kriging': 'Kriging', 'CAI': 'CAI'}[m]

def T(zh, en): return zh if ZH else en

def grid(ax, axis='y'):
    ax.grid(axis=axis, color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)

def panel(ax, s):
    ax.set_title(s, loc='left', fontsize=8.5, pad=4)

def save(fig, name):
    suf = '' if ZH else '_en'
    fig.savefig(OUT + f'{name}{suf}.png', dpi=DPI)
    fig.savefig(OUT + f'{name}{suf}.pdf')
    plt.close(fig)
    print('saved', name + suf)

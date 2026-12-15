"""Draw a descriptive figure. Optional dependency: Matplotlib and a Chinese font."""
from pathlib import Path
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Rectangle
from matplotlib.ticker import FormatStrFormatter

from phase_table import crossing, data, T1, T2


def font(bold=False):
    which = 'CJK_FONT_BOLD' if bold else 'CJK_FONT'
    path = os.environ.get(which, os.environ.get('CJK_FONT',
                          'C:/Windows/Fonts/msyh'+('bd' if bold else '')+'.ttc'))
    if Path(path).is_file():
        return fm.FontProperties(fname=path)
    return fm.FontProperties(family='Noto Sans CJK SC', weight='bold' if bold else 'normal')


regular, heavy = font(), font(True)
ink, muted = '#142D40', '#455D70'
color = dict(A='#DCE9F6', B='#B4E2D7', C='#FCE1A1', D='#F2B5A2')
letters = dict(A='3 + 3', B='3 + 1 + 1 + 1', C='4 + 1 + 1', D='5 + 1')
fig = plt.figure(figsize=(13.4, 7.65), facecolor='white')


def label(x, y, text, size, bold=False, tint=ink, **kw):
    fig.text(x, y, text, fontproperties=heavy if bold else regular,
             fontsize=size, color=tint, **kw)


def curves(x0, x1, kind, count):
    x = [x0+(x1-x0)*i/count for i in range(count+1)]
    bounds = [[19.6]*len(x)]
    for a, b in zip(kind, kind[1:]):
        bounds.append([crossing(h, a+b) for h in x])
    bounds.append([22.]*len(x))
    return [100*h for h in x], bounds, kind


bands = [curves(0, T1[0], 'AB', 150), curves(T1[0], T2[0], 'ACB', 32),
         curves(T2[0], 0.06, 'ADCB', 72)]
label(.066, .926, '六粒子高斯链的最低能量排法', 23, True)
label(.066, .876, '固定最小间距，从下往上读。每跨过一条深色曲线，最低能量的排法就换一次。', 12, tint=muted)
label(.934, .930, 'N = 6    /    9 ≤ s ≤ 22', 12, True, ha='right')
label(.934, .877, '计算机辅助证明草稿', 11, tint=muted, ha='right')
axes = [fig.add_axes([.073, .323, .393, .458]), fig.add_axes([.548, .323, .385, .458])]
for i, ax in enumerate(axes):
    ax.set_title(['最小间距 0 < h ≤ 6%   ·   图示 s ≥ 19.6', '右端放大   ·   两处三相共存'][i], loc='left',
                 pad=13, color=ink, fontproperties=heavy, fontsize=13)
    for x, bounds, kind in bands:
        for k, letter in enumerate(kind):
            ax.fill_between(x, bounds[k], bounds[k+1], color=color[letter], linewidth=0)
        for y in bounds[1:-1]:
            ax.plot(x, y, color=ink, lw=1.6)
    ax.set_xlim((5.55, 6) if i else (0, 6))
    ax.set_ylim(19.6, 22)
    ax.set_xticks([5.55, 5.65, 5.75, 5.85, 5.95, 6] if i else range(7))
    ax.set_yticks([19.6, 20., 20.4, 20.8, 21.2, 21.6, 22.])
    ax.yaxis.set_major_formatter(FormatStrFormatter('%.1f'))
    ax.grid(axis='y', color='white', alpha=.7, linewidth=.85)
    ax.set_xlabel('最小间距占周期的比例  (%)', fontsize=11, color=muted,
                  fontproperties=regular, labelpad=7)
    ax.set_ylabel('s', fontsize=14, color=muted, rotation=0, labelpad=9, style='italic')
    ax.tick_params(labelsize=10, colors=muted, length=0, pad=6)
    for spine in ax.spines.values():
        spine.set_color('#9AAFB7')
    for x, y, tag in ([(2.26, 20.65, 'A'), (4.25, 21.70, 'B')] if not i else
                      [(5.665, 20.24, 'A'), (5.728, 21.62, 'B'),
                       (5.89, 21.11, 'C'), (5.937, 20.45, 'D')]):
        ax.text(x, y, tag, ha='center', va='center', fontweight='bold', fontsize=16, color=ink,
                bbox=dict(facecolor=color[tag], edgecolor='none', pad=2.5))
    if not i:
        ax.add_patch(Rectangle((5.55, 19.60), .45, 2.40, fill=False, lw=1.4,
                               color='#557085', linestyle='--', zorder=4))
    else:
        for tag, (h, s), pos in [('T1', T1, (5.602, 21.32)), ('T2', T2, (5.699, 20.48))]:
            ax.scatter([100*h], [s], s=68, facecolor=ink, edgecolor='white', linewidth=1.5, zorder=6)
            ax.annotate(tag, xy=(100*h, s), xytext=pos, color=ink, fontsize=12, weight='bold',
                        ha='center', va='center', arrowprops=dict(arrowstyle='-', color=ink, lw=1.1))

# One period per strip. A thick link represents an active minimum-gap constraint.
h = .06
r = data(h, 22, 'B')[1]
z = data(h, 21, 'C')[1]
examples = {'A': [-h, 0, h, .5-h, .5, .5+h], 'D': [-2*h, -h, 0, h, 2*h, .5],
            'C': [-1.5*h, -.5*h, .5*h, 1.5*h, z, 1-z], 'B': [-h, 0, h, r, .5, 1-r]}
for j, (tag, sites) in enumerate(examples.items()):
    left = .069+j*.222
    label(left+.004, .181, tag, 12, True, ha='left', va='center',
          bbox=dict(boxstyle='round,pad=.26', fc=color[tag], ec='none'))
    label(left+.033, .181, letters[tag], 12, True, va='center')
    ax = fig.add_axes([left-.004, .108, .19, .046])
    coords = [x+(1-sites[0]-sites[-1])/2 for x in sites]
    ax.set(xlim=(-.017, 1.017), ylim=(-1, 1))
    ax.axis('off')
    ax.plot([0, 1], [0, 0], color='#AAC1CC', lw=1.1, marker='|', ms=10)
    for a, b in zip(coords, coords[1:]):
        if abs(b-a-h) < 1e-10:
            ax.plot([a, b], [0, 0], color=ink, lw=3.5)
    ax.scatter(coords, [0]*6, s=68, ec=ink, fc=[ink, 'white']*3, zorder=5, lw=1.45)
label(.066, .046, '四种排法均以 6% 的间距为例。实心和空心表示交替的符号，粗线连接相距恰好为最小间距的粒子。', 10, tint=muted)
fig.savefig('docs/phases.png', dpi=155, metadata={'Software': 'Matplotlib'})

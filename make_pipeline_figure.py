# -*- coding: utf-8 -*-
"""Schéma du pipeline GrowthLM — tracé par matplotlib, palette sobre."""
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mp
import numpy as np

plt.rcParams.update({'font.family':'DejaVu Sans',
                     'figure.facecolor':'white','savefig.facecolor':'white'})

INK, MID, SOFT, LINE = '#23303A', '#6B7A85', '#EDF1F3', '#C6D0D6'
TEAL = '#2E6F73'
COND = [('Temperature', '#B5713C'), ('Oxygen', '#3D7196'),
        ('pH', '#5B8A55'), ('Medium', '#7C6494')]

fig, ax = plt.subplots(figsize=(14.1, 6.9))
ax.set_xlim(0, 141); ax.set_ylim(0, 69); ax.axis('off')

def entete(x, num, titre, sous):
    ax.text(x, 62.5, num, ha='center', fontsize=20, fontweight='bold', color=INK)
    ax.text(x, 57.3, titre, ha='center', fontsize=15.5, fontweight='bold', color=INK)
    ax.text(x, 53.0, sous, ha='center', fontsize=11, color=MID)

def fleche(x0, x1, y=32):
    ax.annotate('', xy=(x1, y), xytext=(x0, y),
                arrowprops=dict(arrowstyle='-|>', color=TEAL, lw=2.6,
                                mutation_scale=17))

# ── 1 · le génome ───────────────────────────────────────────────────────────
cx = 19
entete(cx, '1', 'Genome', '120 universal marker genes')
ax.add_patch(mp.FancyBboxPatch((cx-13, 35), 26, 10.5,
             boxstyle='round,pad=0.4,rounding_size=5.2',
             facecolor=SOFT, edgecolor=TEAL, lw=2.0))
# chromosome circulaire, tracé simple et juste
th = np.linspace(0, 2*np.pi, 200)
ax.plot(cx-8.2+2.6*np.cos(th), 40.3+2.6*np.sin(th), color=TEAL, lw=2.0)
for i in range(6):
    a = i*2*np.pi/6 + .35
    ax.add_patch(mp.Circle((cx-8.2+2.6*np.cos(a), 40.3+2.6*np.sin(a)), .62,
                 facecolor=TEAL, edgecolor='none'))
for i in range(5):
    ax.add_patch(mp.Circle((cx-1.6+i*2.7, 40.3), .95, facecolor=TEAL, edgecolor='none'))
ax.text(cx, 31.6, 'one bacterium', ha='center', fontsize=11,
        color=MID, style='italic')
ax.annotate('', xy=(cx, 24.5), xytext=(cx, 29.2),
            arrowprops=dict(arrowstyle='-|>', color=TEAL, lw=1.9, mutation_scale=13))
rng = np.random.default_rng(11)
for i in range(14):
    h = rng.uniform(3.4, 10.6)
    ax.add_patch(mp.Rectangle((cx-11.6+i*1.68, 11.5), 1.15, h,
                 facecolor=TEAL, edgecolor='none', alpha=.85))
ax.text(cx, 7.4, 'marker proteins', ha='center', fontsize=11, color=MID)

fleche(34, 41)

# ── 2 · le modèle ───────────────────────────────────────────────────────────
cx = 55
entete(cx, '2', 'ESM-C 600M', 'protein language model')
ax.add_patch(mp.FancyBboxPatch((cx-13, 15.5), 26, 30,
             boxstyle='round,pad=0.4,rounding_size=2.6',
             facecolor='white', edgecolor=INK, lw=1.8, zorder=1))
cols = [cx-9.4+i*3.15 for i in range(7)]
rows = [20.5, 27.5, 34.5, 41.5]
for r in range(3):
    for a in range(7):
        for b in range(7):
            if abs(a-b) <= 1:
                ax.plot([cols[a], cols[b]], [rows[r]+.9, rows[r+1]-.9],
                        color=LINE, lw=.7, zorder=2)
for y in rows:
    for x in cols:
        ax.add_patch(mp.Circle((x, y), .92, facecolor='white',
                     edgecolor=INK, lw=1.1, zorder=3))
ax.text(cx, 11.6, 'reads each protein', ha='center', fontsize=11, color=MID)
ax.text(cx, 7.4, 'frozen weights', ha='center', fontsize=10.5,
        color=MID, style='italic')

fleche(70, 77)

# ── 3 · le vecteur ──────────────────────────────────────────────────────────
cx = 92
entete(cx, '3', 'One vector', 'mean-pooled per organism')
ax.text(cx, 40.4, '120 proteins  →  averaged', ha='center', fontsize=11,
        color=MID, style='italic')
for i in range(26):
    v = rng.uniform(.12, .95)
    ax.add_patch(mp.Rectangle((cx-13+i*1.0, 28.5), .93, 6.6,
                 facecolor=TEAL, edgecolor='none', alpha=v))
ax.add_patch(mp.Rectangle((cx-13, 28.5), 25.9, 6.6, facecolor='none',
             edgecolor=INK, lw=1.4))
ax.text(cx, 24.6, 'one vector per organism', ha='center', fontsize=11, color=MID)
ax.text(cx, 7.4, 'identical for isolates and MAGs', ha='center', fontsize=10.5,
        color=MID, style='italic')

fleche(106, 111.5)

# ── 4 · les prédictions ─────────────────────────────────────────────────────
cx = 125
entete(cx, '4', 'Four conditions', 'multi-task prediction')

def icone(kind, x, y, c):
    if kind == 0:      # thermomètre
        ax.add_patch(mp.FancyBboxPatch((x-.42, y-1.0), .84, 3.0,
                     boxstyle='round,pad=0.12,rounding_size=.42',
                     facecolor='white', edgecolor=c, lw=1.4))
        ax.add_patch(mp.Circle((x, y-1.35), .82, facecolor=c, edgecolor=c, lw=1.2))
    elif kind == 1:    # bulles de gaz
        ax.add_patch(mp.Circle((x-.35, y-.2), 1.02, facecolor='none', edgecolor=c, lw=1.5))
        ax.add_patch(mp.Circle((x+.95, y+1.05), .52, facecolor='none', edgecolor=c, lw=1.3))
    elif kind == 2:    # goutte
        t = np.linspace(-np.pi*0.78, np.pi*0.78, 60)
        px = np.concatenate([x + 1.05*np.sin(t), [x]])
        py = np.concatenate([y - .45 - 1.05*np.cos(t), [y + 1.85]])
        ax.add_patch(mp.Polygon(np.column_stack([px, py]), closed=True,
                     facecolor='none', edgecolor=c, lw=1.5))
    else:              # boîte de Petri
        ax.add_patch(mp.Circle((x, y), 1.25, facecolor='none', edgecolor=c, lw=1.5))
        for dx, dy in [(-.42,.2),(.38,.35),(.1,-.42),(-.2,-.15)]:
            ax.add_patch(mp.Circle((x+dx, y+dy), .22, facecolor=c, edgecolor='none'))

for i, (lab, col) in enumerate(COND):
    y = 43.5 - i*7.4
    ax.add_patch(mp.FancyBboxPatch((cx-13.5, y-2.7), 27, 5.4,
                 boxstyle='round,pad=0.3,rounding_size=1.7',
                 facecolor=col, edgecolor=col, lw=1.4, alpha=.13))
    ax.add_patch(mp.FancyBboxPatch((cx-13.5, y-2.7), 27, 5.4,
                 boxstyle='round,pad=0.3,rounding_size=1.7',
                 facecolor='none', edgecolor=col, lw=1.4))
    icone(i, cx-10.4, y, col)
    ax.text(cx+2.2, y, lab, ha='center', va='center', fontsize=12.5, color=INK)
ax.text(cx, 11.6, 'how to grow it', ha='center', fontsize=11,
        color=MID, style='italic')

# ── bandeau ─────────────────────────────────────────────────────────────────
ax.plot([5, 136], [3.4, 3.4], color=LINE, lw=1.3)
ax.text(5, .3, 'GrowthLM', fontsize=15, fontweight='bold', color=INK, ha='left')
ax.text(136, .5, 'trained on 9,170 strains from BacDive  ·  38 phyla',
        fontsize=11.5, color=MID, ha='right')

plt.savefig('growthlm_pipeline.png', dpi=132, bbox_inches='tight',
            facecolor='white', pad_inches=.3)
print('growthlm_pipeline.png')

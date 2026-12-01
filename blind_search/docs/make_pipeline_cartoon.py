"""Draw the cartoon flowchart of the whole pipeline, from downloaded Gaia DR4
data to the assessment of which planets were found
(blind_search/docs/pipeline_cartoon.png).

Seven steps in plain words (roughly high-school level), one row each: the step
(left box) and a small sketch with the reason for the step (grey panel, right).
More detail: make_flowchart_simple.py and make_flowchart.py.

Usage: python -I blind_search/docs/make_pipeline_cartoon.py [--test]
(--test writes /tmp/pipeline_cartoon_test.png)
"""

import os
import sys
import textwrap

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))   # repository root

W = 17.0                    # canvas width, inches
FS = 16                     # body font size
LINE = 0.34                 # line height, inches
X_BOX, W_BOX = 1.5, 8.3     # step boxes (left)
X_PAN, W_PAN = 10.25, 6.4   # grey background panels (right)
SK_W, SK_H = 2.45, 1.55     # sketch size inside a panel, inches
WRAP_BOX, WRAP_PAN = 62, 29
GAP = 0.55                  # vertical gap between rows

STEPS = [
    dict(title='1. Download the Gaia data for one star',
         do=['About 50--150 \\emph{transits}: the times Gaia looked at the star, over about 5 years.',
             'Each transit gives about 9 measurements of the star\'s position, one per detector (CCD).',
             'Reformat the file: one row per measurement.'],
         why='Gaia spins as it scans the sky, so each transit measures the position along one '
             'direction only, and that direction changes from transit to transit.',
         sketch='transits'),
    dict(title='2. Clean and combine each transit',
         do=['Keep only the measurements that Gaia itself used.',
             'Combine the 9 measurements of a transit into one position: their median (middle value).',
             'Error bar: how much that median changes when the 9 values are resampled at random '
             '(the \\emph{bootstrap}).',
             ('sub', 'The formal per-transit measurement error is approximated by the standard deviation '
                     'of the bootstrapped medians, $\\sigma_k$, with a lower limit of '
                     'median(\\texttt{ipd\\_error\\_al})$/\\sqrt{n}$.')],
         why='The median ignores one or two bad measurements. The error bar comes from how much the '
             '9 values disagree.',
         sketch='combine'),
    dict(title='3. Remove the star\'s normal motion',
         do=['Fit 5 numbers: the star\'s position (2), its steady drift across the sky '
             '(\\emph{proper motion}, 2) and its yearly back-and-forth (\\emph{parallax}, 1).',
             'If the data need it: add a slow curve (\\emph{trend}) for a very distant companion.',
             'Allow scatter larger than the error bars (\\emph{jitter}).'],
         why='What is left over contains the pull of any planet on the star, plus noise.',
         sketch='motion'),
    dict(title='4. Look for a repeating wobble',
         do=['Try hundreds of orbital periods, from 20 days to twice the length of the data.',
             'At each period, add a planet on a circular orbit and measure how much the fit improves.',
             'Score: that improvement minus a penalty for the 5 extra numbers the planet adds '
             '($\\Delta$BIC).'],
         why='A planet makes the star wobble with the planet\'s period, so a high score at one '
             'period points to a planet there.',
         sketch='periodogram'),
    dict(title='5. Set the bar',
         do=['Make 50 \\emph{noise-sampled datasets}: at the real transit times, the model so far '
             '(the star\'s motion and the planets already found, but no new planet) plus random noise.',
             ('sub', 'The noise has standard deviation $\\sqrt{\\sigma_k^2+s_\\mathrm{pair}^2}$ ($\\sigma_k$ from step 2). '
                     '$s_\\mathrm{pair}$ is the scan-pair jitter, fitted iteratively to the real data (one value for all transits of the '
                     'star) and held fixed while the datasets are made.'),
             'Run step 4 on each dataset and keep its highest score.',
             'The bar is the score that noise alone exceeds in only 1 search out of 1000.'],
         why='With hundreds of periods tried, noise alone gives some high scores. These datasets '
             'contain no new planet, so they show how high.',
         sketch='threshold'),
    dict(title='6. Decide',
         do=['Is the highest real score above the bar?',
             'Yes: a planet is found. Fit its full orbit (also oval orbits) together with the planets '
             'found before. Then go back to step 4 (up to 4 planets).',
             'No: stop.'],
         why='Each planet found becomes part of the model, so the next search can find a weaker '
             'planet.',
         sketch='decide'),
    dict(title='7. Assess the result',
         do=['Compare the planets found with the known planets of the star (orbits from radial '
             'velocities, which Gaia never saw).',
             'A known planet is \\emph{recovered} if a planet found has a period within 25\\% of its '
             'period. Otherwise it is \\emph{missed}.',
             'A planet found that matches no known planet is \\emph{spurious}, or a new candidate.'],
         why='Over many stars, this shows which known planets Gaia can find on its own. A missed '
             'planet can simply be too small for Gaia.',
         sketch='assess'),
]

C_STEP, C_EDGE = '#dbe8f8', '#2b5d9c'
C_LOOP = '#fdf0cf'
C_PAN, C_PAN_EDGE = '#eeeeee', '#888888'


def lines(text, width):
    return textwrap.wrap(text, width=width, break_long_words=False)


IND = 0.24                  # indent of a bullet's continuation lines, inches


def box_lines(step):
    """(indent in inches, text) per line; an item ('sub', text) is a
    sub-bullet of the item before it (LaTeX drops leading spaces, so the
    indents are x offsets)."""
    out = []
    for it in step['do']:
        if isinstance(it, tuple):
            ls = lines(it[1], WRAP_BOX - 6)
            out += [(IND, '-- ' + l) if i == 0 else (2*IND, l) for i, l in enumerate(ls)]
        else:
            ls = lines(it, WRAP_BOX)
            out += [(0.0, '$\\bullet$ ' + l) if i == 0 else (IND, l) for i, l in enumerate(ls)]
    return out


def row_height(step):
    hb = 0.75 + LINE*len(box_lines(step)) + 0.25
    hp = 0.25 + max(SK_H + 0.15, LINE*len(lines(step['why'], WRAP_PAN)) + 0.2) + 0.1
    return max(hb, hp)


# --- sketches (each draws into an axes with axis off) ------------------------

def sk_transits(ax, rng):
    t = np.sort(np.arange(0.1, 5.0, 0.27) + rng.uniform(-0.06, 0.06, len(np.arange(0.1, 5.0, 0.27))))
    ang = rng.uniform(0, np.pi, len(t))
    ax.plot([0, 5.2], [0, 0], color='k', lw=1.5)
    ax.plot(t, np.zeros_like(t), 'o', color=C_EDGE, ms=4)
    for x, a in zip(t, ang):
        ax.plot([x - 0.12*np.cos(a), x + 0.12*np.cos(a)], [0.45 - 0.3*np.sin(a), 0.45 + 0.3*np.sin(a)],
                color='0.35', lw=1.2)
    ax.text(2.6, -0.45, 'time (about 5 years)', ha='center', va='top', fontsize=FS - 4)
    ax.text(2.6, 0.95, 'one direction per transit', ha='center', va='bottom', fontsize=FS - 4)
    ax.set_xlim(-0.2, 5.4)
    ax.set_ylim(-1.0, 1.4)


def sk_combine(ax, rng):
    y = np.array([-0.5, -0.3, -0.15, -0.05, 0.05, 0.15, 0.3, 0.5, 1.35])
    ax.plot(rng.uniform(-0.15, 0.15, 9), y, 'o', color='0.4', ms=7)
    ax.annotate('', xy=(1.25, 0.1), xytext=(0.4, 0.1), arrowprops=dict(arrowstyle='-|>', lw=1.8, color='k'))
    ax.errorbar([1.7], [np.median(y)], yerr=[0.3], fmt='o', color=C_EDGE, ms=10, capsize=7, lw=2.5)
    ax.text(0.0, -1.0, '9 values', ha='center', va='top', fontsize=FS - 4)
    ax.text(1.7, -1.0, 'one point', ha='center', va='top', fontsize=FS - 4)
    ax.set_xlim(-0.5, 2.2)
    ax.set_ylim(-1.6, 1.6)


def sk_motion(ax, rng):
    t = np.linspace(0, 5, 600)
    x, y = 0.55*t + 0.35*np.cos(2*np.pi*t), 0.25*t + 0.22*np.sin(2*np.pi*t)
    ax.plot(x, y, color=C_EDGE, lw=2)
    ax.plot([0, 2.75], [0, 1.25], ls='--', color='0.4', lw=1.4)
    ax.text(1.5, -0.55, 'drift + yearly loops', ha='center', va='top', fontsize=FS - 4)
    ax.set_xlim(-0.5, 3.2)
    ax.set_ylim(-1.0, 1.7)
    ax.set_aspect('equal')


def periodogram(rng, peak=True, scale=1.0):
    lp = np.linspace(0, 1, 400)
    y = np.abs(np.convolve(rng.normal(0, 1, 400), np.ones(9)/3, mode='same'))*scale
    if peak:
        y += 5.5*np.exp(-0.5*((lp - 0.62)/0.012)**2)
    return lp, y


def sk_periodogram(ax, rng):
    lp, y = periodogram(rng)
    ax.plot(lp, y, color=C_EDGE, lw=1.6)
    ax.annotate('planet?', xy=(0.62, 6.0), xytext=(0.25, 6.4), fontsize=FS - 4,
                arrowprops=dict(arrowstyle='-|>', lw=1.3, color='k'), va='center')
    axis_labels(ax, 'trial period', 'score')


def sk_threshold(ax, rng):
    for _ in range(8):
        lp, y = periodogram(rng, peak=False)
        ax.plot(lp, y, color='0.65', lw=0.8)
    ax.axhline(4.2, color='#b00020', ls='--', lw=2)
    ax.text(0.98, 4.5, 'bar', color='#b00020', ha='right', va='bottom', fontsize=FS - 3)
    axis_labels(ax, 'trial period', 'score')
    ax.set_ylim(0, 7.5)


def sk_decide(ax, rng):
    lp, y = periodogram(rng)
    ax.plot(lp, y, color=C_EDGE, lw=1.6)
    ax.axhline(4.2, color='#b00020', ls='--', lw=2)
    ax.text(0.05, 6.9, 'above the bar: planet', ha='left', va='center', fontsize=FS - 4)
    axis_labels(ax, 'trial period', 'score')
    ax.set_ylim(0, 7.5)


def sk_assess(ax, rng):
    rows = [('known planet b', 'recovered', '#2e7d32'), ('known planet c', 'missed', '#b00020'),
            ('found, no match', 'spurious?', '#b88a00')]
    for k, (a, b, c) in enumerate(rows):
        ax.text(0.0, 2 - k, a, ha='left', va='center', fontsize=FS - 3)
        ax.text(1.0, 2 - k, b, ha='right', va='center', fontsize=FS - 3, color=c, fontweight='bold')
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.6, 2.6)


def axis_labels(ax, xl, yl):
    ax.annotate('', xy=(1.02, 0), xytext=(0, 0), xycoords='axes fraction',
                arrowprops=dict(arrowstyle='-|>', lw=1.3, color='k'))
    ax.annotate('', xy=(0, 1.02), xytext=(0, 0), xycoords='axes fraction',
                arrowprops=dict(arrowstyle='-|>', lw=1.3, color='k'))
    ax.text(0.5, -0.06, xl, transform=ax.transAxes, ha='center', va='top', fontsize=FS - 4)
    ax.text(-0.05, 0.5, yl, transform=ax.transAxes, ha='right', va='center', rotation=90, fontsize=FS - 4)


SKETCH = dict(transits=sk_transits, combine=sk_combine, motion=sk_motion, periodogram=sk_periodogram,
              threshold=sk_threshold, decide=sk_decide, assess=sk_assess)


def arrow(ax, p0, p1, color='#222222'):
    ax.annotate('', xy=p1, xytext=p0,
                arrowprops=dict(arrowstyle='-|>', lw=2.6, color=color, mutation_scale=26))


def main(test=False):
    import matplotlib
    matplotlib.rc_file(os.path.join(ROOT, 'matplotlibrc'))
    os.environ['PATH'] = '/Library/TeX/texbin:' + os.environ.get('PATH', '')
    matplotlib.rcParams.update({'text.usetex': True, 'font.family': 'serif',
                                'font.serif': ['Computer Modern Roman'],
                                'text.latex.preamble': r'\usepackage{amsmath}\usepackage{amssymb}'})
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch

    rng = np.random.default_rng(4)
    hs = [row_height(s) for s in STEPS]
    head = 1.9
    H = head + sum(hs) + GAP*(len(STEPS) - 1) + 0.5
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis('off')
    ax.text(W/2, H - 0.55, '\\textbf{From Gaia DR4 data to planet detections: the blind search in 7 steps}',
            fontsize=FS + 8, ha='center', va='center')
    ax.text(W/2, H - 1.15, '\\emph{Blind}: steps 1--6 use only the Gaia data of the star. The known planets '
            'enter only in step 7.', fontsize=FS + 1, ha='center', va='center')
    ax.text(X_BOX + W_BOX/2, H - head + 0.2, '\\textbf{what happens}', fontsize=FS, ha='center', va='center',
            color=C_EDGE)
    ax.text(X_PAN + W_PAN/2, H - head + 0.2, '\\textbf{why} (sketch and reason)', fontsize=FS, ha='center',
            va='center', color='0.35')

    ytop, mids = H - head, []
    for k, (s, h) in enumerate(zip(STEPS, hs)):
        face = C_LOOP if k in (3, 4, 5) else C_STEP
        ax.add_patch(FancyBboxPatch((X_BOX, ytop - h), W_BOX, h, boxstyle='round,pad=0.02,rounding_size=0.12',
                                    fc=face, ec=C_EDGE, lw=2.2))
        ax.add_patch(FancyBboxPatch((X_PAN, ytop - h), W_PAN, h, boxstyle='round,pad=0.02,rounding_size=0.12',
                                    fc=C_PAN, ec=C_PAN_EDGE, lw=1.5))
        y = ytop - 0.42
        ax.text(X_BOX + 0.25, y, f"\\textbf{{{s['title']}}}", fontsize=FS + 2, va='center')
        y -= 0.5
        for ind, l in box_lines(s):
            ax.text(X_BOX + 0.3 + ind, y, l, fontsize=FS, va='center')
            y -= LINE
        # sketch (left of the panel) and reason (right of the panel)
        sk = fig.add_axes([(X_PAN + 0.25)/W, (ytop - h/2 - SK_H/2)/H, SK_W/W, SK_H/H])
        sk.axis('off')
        SKETCH[s['sketch']](sk, rng)
        wl = lines(s['why'], WRAP_PAN)
        y = ytop - h/2 + LINE*(len(wl) - 1)/2
        for l in wl:
            ax.text(X_PAN + SK_W + 0.55, y, l, fontsize=FS - 1, va='center', color='0.15')
            y -= LINE
        mids.append((ytop, ytop - h))
        ytop -= h + GAP

    xm = X_BOX + W_BOX/2
    for k in range(len(STEPS) - 1):
        arrow(ax, (xm, mids[k][1] - 0.03), (xm, mids[k + 1][0] + 0.05))
    ax.text(xm + 0.2, (mids[5][1] + mids[6][0])/2, '\\textbf{no}: stop searching', fontsize=FS, va='center')
    # loop from step 6 back to step 4 (left side)
    xl = X_BOX - 0.65
    y6, y4 = (mids[5][0] + mids[5][1])/2, (mids[3][0] + mids[3][1])/2
    ax.plot([X_BOX - 0.02, xl], [y6, y6], color='#222222', lw=2.6, solid_capstyle='butt')
    ax.plot([xl, xl], [y6, y4], color='#222222', lw=2.6, solid_capstyle='butt')
    arrow(ax, (xl, y4), (X_BOX - 0.03, y4))
    ax.text(xl - 0.15, (y4 + y6)/2, '\\textbf{yes}: search for the next planet', fontsize=FS, rotation=90,
            ha='right', va='center')
    out = '/tmp/pipeline_cartoon_test.png' if test else os.path.join(HERE, 'pipeline_cartoon.png')
    fig.savefig(out, dpi=110)
    print('wrote', out)


if __name__ == '__main__':
    main('--test' in sys.argv)

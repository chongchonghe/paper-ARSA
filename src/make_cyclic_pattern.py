"""Fig. of the paper (fig:cyclic_pattern): the closed periodic test in which phi changes in every cell each time a
wavelength of the temperature pattern passes, from data/cyclic_pattern.csv (written by sim_cyclic_pattern.jl).
(a) The largest L1 error of the gas temperature over the 200 wavelengths traveled, against h/phi0 at the hot
peak, for the three tau_c of the cold gas (markers), RSLA (blue, open) and ARSA (orange, filled), at the RSLA
step. (b) The largest change of the total energy W over the run, in units of the initial thermal energy of the
gas, likewise. (c) The change of W against wavelengths traveled in the case FOCUS, where the ARSA's change exceeds the
RSLA's by the largest factor, with the switching sum S = Q - Q(t1) of the ARSA (dotted). (d) The case STEPCASE at
1, 1/2 and 1/4 of the RSLA step: the largest L1 error in per cent (solid) and the largest |W - W0| (dashed).
Writes figures/cyclic_pattern.pdf.

    python make_cyclic_pattern.py
"""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from paper_style import STYLE, TEXTWIDTH, C1, C2, read, col, save

FOCUS = (0.03, 5.0)                  # (h/phi0, tau_c of the cold gas) of panel (c)
STEPCASE = (0.3, 5.0)                # the case run at smaller steps, panel (d)
MARK = {3.0: 'v', 5.0: 'o', 10.0: '^'}
FLOOR = 1e-9                         # |W - W0| below this (round-off) is drawn at FLOOR in panel (b)

rows = read('cyclic_pattern.csv')
hr, tau, run, step = col(rows, 'hr'), col(rows, 'tau_cold'), col(rows, 'run', str), col(rows, 'step')
cyc, l1, dW, dQ = col(rows, 'cycle'), col(rows, 'l1'), col(rows, 'dW_th'), col(rows, 'dQ_th')


def sel(h, t, r, s=1.0):
    return (hr == h) & (tau == t) & (run == r) & (step == s)


HR, TAUS = sorted(set(hr)), sorted(set(tau))
with plt.rc_context(STYLE):
    fig, ax = plt.subplots(2, 2, figsize=(TEXTWIDTH, 0.66 * TEXTWIDTH))
    for t in TAUS:
        for r, c in (('rsla', C1), ('arsa', C2)):
            e = [100 * l1[sel(h, t, r)].max() for h in HR]
            w = [max(np.abs(dW[sel(h, t, r)]).max(), FLOOR) for h in HR]
            kw = dict(color=c, marker=MARK[t], ms=4, lw=0.8, mfc='white' if r == 'rsla' else c)
            ax[0, 0].plot(HR, e, **kw)
            ax[0, 1].plot(HR, w, **kw)
    for a in ax[0]:
        a.set_xscale('log'); a.set_xlabel(r'$\hat{h}/\phi_0$ at the hot peak')
    ax[0, 0].set_ylabel(r'largest $L_1$ error of $T$ [\%]')
    ax[0, 1].set_yscale('log'); ax[0, 1].set_ylabel(r'largest $|W - W_0|/E_{\rm th,0}$')
    hand = [Line2D([], [], color=C1, marker='o', mfc='white', lw=0.8, label='RSLA'),
            Line2D([], [], color=C2, marker='o', lw=0.8, label='ARSA')]
    hand += [Line2D([], [], color='0.4', marker=MARK[t], ls='', ms=4, label=rf'$\tau_{{\rm c}} = {t:g}$--${t / 2:g}$')
             for t in TAUS]
    fig.legend(handles=hand, ncol=5, loc='outside upper center')

    a = ax[1, 0]
    for r, c in (('rsla', C1), ('arsa', C2)):
        m = sel(*FOCUS, r)
        a.plot(cyc[m], dW[m], color=c, lw=1.0, label=r.upper() + r', $W - W_0$')
    m = sel(*FOCUS, 'arsa')
    a.plot(cyc[m], dQ[m], color=C2, lw=1.0, ls=':', label=r'ARSA, $S$')
    a.axhline(0, color='0.6', lw=0.5)
    a.set_xlabel('wavelengths traveled'); a.set_ylabel(r'energy change $/E_{\rm th,0}$')
    a.set_title(rf'(c) $\hat{{h}}/\phi_0 = {FOCUS[0]:g}$, $\tau_{{\rm c}} = {FOCUS[1]:g}$--${FOCUS[1] / 2:g}$', loc='left')
    a.legend(loc='center left')

    a = ax[1, 1]
    steps = sorted(set(step[(hr == STEPCASE[0]) & (tau == STEPCASE[1])]))
    for r, c in (('rsla', C1), ('arsa', C2)):
        e = [100 * l1[sel(*STEPCASE, r, s)].max() for s in steps]
        w = [np.abs(dW[sel(*STEPCASE, r, s)]).max() for s in steps]
        a.plot(steps, e, color=c, marker='o', ms=4, lw=1.0, mfc='white' if r == 'rsla' else c)
        a.plot(steps, w, color=c, marker='s', ms=3.5, lw=1.0, ls='--', mfc='white' if r == 'rsla' else c)
    a.set_xscale('log', base=2); a.set_yscale('log')
    a.set_xticks(steps, [r'$1/4$', r'$1/2$', r'$1$'])
    a.set_xlabel(r'$\Delta t$ / RSLA step')
    a.set_title(rf'(d) $\hat{{h}}/\phi_0 = {STEPCASE[0]:g}$, $\tau_{{\rm c}} = {STEPCASE[1]:g}$--${STEPCASE[1] / 2:g}$', loc='left')
    a.legend(handles=[Line2D([], [], color='0.3', marker='o', ms=4, lw=1.0, label=r'largest $L_1$ error of $T$ [\%]'),
                      Line2D([], [], color='0.3', marker='s', ms=3.5, lw=1.0, ls='--',
                             label=r'largest $|W - W_0|/E_{\rm th,0}$')], loc='lower right')
    ax[0, 0].set_title('(a) accuracy', loc='left'); ax[0, 1].set_title('(b) total energy', loc='left')
    save(fig, 'cyclic_pattern')

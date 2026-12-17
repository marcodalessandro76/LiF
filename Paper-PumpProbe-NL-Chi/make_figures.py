"""
Figures of the article (Paper-PumpProbe-NL-Chi/main.tex), made from the data files Data/<name>.npz written on the
cluster by export_data.py. This script needs only numpy and matplotlib, so that the figures can be made and checked on
the laptop:

    python make_figures.py [figure ...] [--data DIR] [--out DIR]

Without figure names all the figures are made, as vector PDF files in Figures/ (the color maps are rasterized inside
the PDF). The numbers and the calculations are in Notes/make_figures.py (data functions) and export_data.py; here only
the style of the article and the layout of the panels.
"""
import os
import math
import argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

HERE = os.path.dirname(os.path.abspath(__file__))

# Style of the article (Phys. Rev. B, revtex4-2 reprint: column width 3.375 in, page width 7.0 in; Computer Modern
# fonts as in the text)
COLUMN, PAGE = 3.375, 7.0
plt.rcParams.update({
    'font.family': 'serif', 'font.serif': ['cmr10', 'Computer Modern Roman', 'DejaVu Serif'],
    'mathtext.fontset': 'cm', 'axes.formatter.use_mathtext': True, 'axes.unicode_minus': False,
    'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8, 'legend.fontsize': 7, 'xtick.labelsize': 7,
    'ytick.labelsize': 7, 'axes.linewidth': 0.6, 'lines.linewidth': 1.0,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4,
    'xtick.major.size': 3, 'ytick.major.size': 3, 'xtick.minor.size': 1.5, 'ytick.minor.size': 1.5,
    'legend.frameon': False, 'legend.handlelength': 1.8,
    'savefig.dpi': 400, 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.02, 'pdf.fonttype': 42})

# colors: RT (reference) black, chi with the accumulated envelope blue, chi with the envelope at the probe time red
C_RT, C_ACC, C_PT, C_PROBE, C_PUMP = 'k', '#1f5fbf', '#d62728', '#1f5fbf', '#d62728'
CMAP = 'RdBu_r'
LAB_DIM = r'$\Delta\mathrm{Im}\,\varepsilon$ ($10^{-3}$)'
ZOOM_E, ZOOM = 11.0, 10                     # maps of Fig. maps below ZOOM_E (eV) multiplied by ZOOM


def load(data, name):
    return np.load(os.path.join(data, name + '.npz'))


def fig_rt_setup(data, out):
    """
    Pump field of the RT simulations, its envelope and maximum t_P, and five probe times (the first and the last of the
    41, window shaded, and three in between, the delays of Fig. dchi_cuts); top axis: the delays.
    """
    d = load(data, 'rt_setup')
    t, t_P, sigma, t_p = d['t'], float(d['t_P']), float(d['sigma']), d['t_probes']
    f = np.exp(-(t - t_P)**2 / (2 * sigma**2))
    fig, ax = plt.subplots(figsize=(COLUMN, 1.9))
    ax.axvspan(t_p[0], t_p[-1], color=C_PUMP, alpha=0.03, lw=0)
    ax.plot(t, d['field'], 'k', lw=0.7, label=r'$E_{\mathrm{P}}(t)/E_{0\mathrm{P}}$')
    ax.plot(t, f, color=C_PROBE, ls='--', lw=0.8, label=r'$\pm f(t-t_{\mathrm{P}})$')
    ax.plot(t, -f, color=C_PROBE, ls='--', lw=0.8)
    for tp in t_p:
        ax.axvline(tp, color=C_PUMP, lw=0.8)
    ax.axvline(t_P, color='gray', ls=':', lw=0.8)
    ax.plot([], [], color=C_PUMP, lw=0.8, label=r'probe times $t_{\mathrm{p}}$')
    ax.set_xlim(4, 28)
    ax.set_ylim(-1.15, 1.15)
    ax.set_xlabel('time (fs)')
    ax.tick_params(top=False)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.27), ncol=3, fontsize=6.5, handlelength=1.5)
    top = ax.twiny()                                                  # delays tau = t_p - t_P on the top axis
    top.set_xlim(ax.get_xlim())
    top.set_xticks(t_p)
    top.set_xticklabels(['$%.1f$' % (tp - t_P) for tp in t_p], color=C_PUMP, fontsize=6.5)
    top.tick_params(direction='in', length=2)
    fig.savefig(os.path.join(out, 'rt_setup.pdf'))
    plt.close(fig)


def fig_envelope_weight(data, out, eta=0.6, tmax=4.0):
    """
    Weight W(tau, t) of the accumulated envelope (Eq. W of the article) at the delays of Fig. dchi_cuts, for the pump of
    the RT simulations (sigma from rt_setup); dashed: f^2(tau), the weight of the envelope at the probe time; shaded:
    the decay exp(-eta t) of the coherences created by the probe (eta in eV, the smoothing of the RT spectra).
    """
    hbar = 0.6582119569                                               # eV fs
    taus, sigma = load(data, 'dchi_cuts')['taus'], float(load(data, 'rt_setup')['sigma'])
    erf = np.vectorize(math.erf)
    t = np.linspace(1e-6, tmax, 400)
    fig, ax = plt.subplots(figsize=(COLUMN, 1.9))
    ax.fill_between(t, 0, np.exp(-eta * t / hbar), color='gray', alpha=0.15, lw=0, label=r'$e^{-\eta t}$')
    for tau, c in zip(taus, [C_ACC, 'k', C_PT]):
        W = np.sqrt(np.pi) * sigma / (2 * t) * (erf((tau + t) / sigma) - erf(tau / sigma))
        ax.plot(t, W, color=c, lw=1.1, label=r'$\tau = %+.2f$ fs' % tau)
        ax.axhline(np.exp(-tau**2 / sigma**2), color=c, lw=0.6, ls='--')
    ax.set_xlim(0, tmax)
    ax.set_ylim(0, 1.38)                                              # room for the legend above the curves
    ax.set_xlabel(r'$t$ (fs)')
    ax.set_ylabel(r'$W(\tau,t)$')
    ax.minorticks_on()
    ax.legend(loc='upper center', ncol=2, fontsize=6.5)
    fig.savefig(os.path.join(out, 'envelope_weight.pdf'))
    plt.close(fig)


def fig_eq_hsex(data, out, erange=(8, 20)):
    """
    Im eps at equilibrium with HSEX: RT probe-only simulation, 1 + 4 pi chi1 of the chi runs, IP RT for reference.
    """
    d = load(data, 'eq_hsex')
    E, E_ip, f = d['E'], d['E_ip'], d['freqs']
    s, s_ip = (E >= erange[0]) & (E <= erange[1]), (E_ip >= erange[0]) & (E_ip <= erange[1])
    fig, ax = plt.subplots(figsize=(COLUMN, 2.1))
    ax.plot(E_ip[s_ip], d['eps_rt_ip'][s_ip].imag, color='gray', ls=':', lw=1, label='RT, independent particles')
    ax.plot(E[s], d['eps_rt'][s].imag, color=C_RT, lw=1.2, label='RT, HSEX')
    ax.plot(f, d['eps_chi'].imag, color=C_PT, ls='--', lw=1, label=r'$1+4\pi\chi^{(1)}$, HSEX')
    ax.set_xlabel('energy (eV)')
    ax.set_ylabel(r'$\mathrm{Im}\,\varepsilon$')
    ax.set_xlim(*erange)
    ax.set_ylim(0, 1.45 * d['eps_rt'][s].imag.max())                # room for the legend above the curves
    ax.minorticks_on()
    ax.legend(loc='upper right')
    fig.savefig(os.path.join(out, 'eq_hsex.pdf'))
    plt.close(fig)


def fig_chi3_hsex(data, out):
    """
    Re and Im chi_0, chi_+, chi_- with HSEX vs the frequency of the spectrum, with the exciton E_x and its replicas
    E_x + 2wP (chi_+) and E_x - 2wP (chi_-).
    """
    d = load(data, 'chi3_hsex')
    w, Ex, wP = d['w'], float(d['Ex']), float(d['wP'])
    keys = [('chi_0', r'$\chi^{(3)}_0$', [(Ex, '--')]), ('chi_p', r'$\chi^{(3)}_+$', [(Ex, ':'), (Ex + 2 * wP, '--')]),
            ('chi_m', r'$\chi^{(3)}_-$', [(Ex, ':'), (Ex - 2 * wP, '--')])]
    fig, axes = plt.subplots(1, 3, figsize=(PAGE, 1.9), sharex=True)
    for ax, (key, lab, lines) in zip(axes, keys):
        for x, ls in lines:
            ax.axvline(x, color='gray', lw=0.6, ls=ls)
        ax.plot(w, d[key].real / 1e2, color=C_ACC, ls='--', lw=1, label='Re')
        ax.plot(w, d[key].imag / 1e2, color=C_PT, lw=1, label='Im')
        ax.axhline(0, color='gray', lw=0.4)
        ax.text(0.05, 0.92, lab, transform=ax.transAxes, va='top', fontsize=9)
        ax.set_xlabel('energy (eV)')
        ax.set_xlim(w[0], w[-1])
        ax.minorticks_on()
    axes[0].set_ylabel(r'$\chi$ ($10^2$ au)')
    fig.tight_layout(w_pad=0.8, rect=(0, 0.08, 1, 1))
    fig.legend(*axes[0].get_legend_handles_labels(), loc='lower center', bbox_to_anchor=(0.5, 0.0), ncol=2)
    fig.savefig(os.path.join(out, 'chi3_hsex.pdf'))
    plt.close(fig)


def zoom(E, y):
    # signal below ZOOM_E multiplied by ZOOM (small signal at the replica of the exciton in chi_-)
    return y * np.where(E < ZOOM_E, ZOOM, 1.)


def fig_dchi_cuts(data, out, erange=(8.7, 17)):
    """
    Im Delta eps at three delays: RT even part vs 4 pi dchi with the envelope at the probe time and accumulated.
    """
    d = load(data, 'dchi_cuts')
    E, w, taus = d['E'], d['w'], d['taus']
    s = (E >= erange[0]) & (E <= erange[1])
    fig, axes = plt.subplots(len(taus), 1, figsize=(COLUMN, 1.35 * len(taus) + 0.55), sharex=True)
    for k, ax in enumerate(axes):
        ax.plot(E[s], 1e3 * d['rt_even'][k][s].imag, color=C_RT, lw=1.3, label='RT, third order (even part)')
        ax.plot(w, 1e3 * d['chi_probe_time'][k].imag, color=C_PT, ls='--', lw=1,
                label=r'from the $\chi$, envelope at the probe time')
        ax.plot(w, 1e3 * d['chi_accumulated'][k].imag, color=C_ACC, lw=1, label=r'from the $\chi$, accumulated envelope')
        ax.axhline(0, color='gray', lw=0.4)
        ax.set_ylabel(LAB_DIM)
        ax.text(0.97, 0.9, r'$\tau = %+.2f$ fs' % taus[k], transform=ax.transAxes, va='top', ha='right', fontsize=7.5)
        ax.minorticks_on()
    axes[-1].set_xlabel('probe energy (eV)')
    axes[-1].set_xlim(*erange)
    fig.tight_layout(h_pad=0.2, rect=(0, 0.1, 1, 1))
    fig.legend(*axes[0].get_legend_handles_labels(), loc='lower center', bbox_to_anchor=(0.55, 0.0), ncol=1)
    fig.savefig(os.path.join(out, 'dchi_cuts.pdf'))
    plt.close(fig)


def map_panel(ax, taus, Em, y, v):
    # color map of y (delays, energies) with the symmetric color scale [-v, v]
    return ax.pcolormesh(taus, Em, y.T, cmap=CMAP, norm=TwoSlopeNorm(0, -v, v), shading='gouraud', rasterized=True)


def fig_maps(data, out):
    """
    Delta Im eps vs the delay and the probe energy: RT even part and chi with the accumulated envelope (same color
    scale), and the two spectra averaged over the delays of the maps.
    """
    d = load(data, 'maps')
    taus, Em = d['taus'], d['Em']
    rt, chi = 1e3 * d['rt'], 1e3 * d['chi_accumulated']
    v = max(np.abs(rt).max(), np.abs(chi).max())
    rt_z, chi_z = zoom(Em, rt), zoom(Em, chi)                       # maps only: x ZOOM below ZOOM_E
    fig = plt.figure(figsize=(PAGE, 2.6))
    gs = fig.add_gridspec(1, 5, width_ratios=[2, 2, 0.08, 0.3, 1.2], wspace=0.08)
    axes = [fig.add_subplot(gs[0])]
    axes += [fig.add_subplot(gs[k], sharey=axes[0]) for k in [1, 4]]
    for ax, y, t in zip(axes[:2], [rt_z, chi_z], ['RT (even part)', r'$\chi$, accumulated envelope']):
        pc = map_panel(ax, taus, Em, y, v)
        ax.set_xlabel(r'delay $\tau$ (fs)')
        ax.set_title(t)
    cb = fig.colorbar(pc, cax=fig.add_subplot(gs[2]))
    cb.ax.tick_params(direction='in')
    axes[0].set_ylabel('probe energy (eV)')
    axes[2].plot(rt.mean(axis=0), Em, color=C_RT, lw=1.3, label='RT')
    axes[2].plot(chi.mean(axis=0), Em, color=C_ACC, ls='--', lw=1, label=r'$\chi$')
    axes[2].axvline(0, color='gray', lw=0.4)
    axes[2].set_xlabel(LAB_DIM)
    axes[2].set_title(r'average over $\tau$')
    axes[2].legend(loc='lower left')
    axes[2].minorticks_on()
    for ax in axes[1:]:
        ax.tick_params(labelleft=False)
    for ax in axes[:2]:
        ax.axhline(ZOOM_E, color='k', lw=0.5, ls=':')
        ax.text(0.97, (ZOOM_E - 0.15 - Em[0]) / (Em[-1] - Em[0]), r'$\times%d$' % ZOOM, transform=ax.transAxes,
                ha='right', va='top', fontsize=7)
    axes[0].set_ylim(Em[0], Em[-1])
    fig.savefig(os.path.join(out, 'maps.pdf'))
    plt.close(fig)


def fig_dcac_maps(data, out):
    """
    DC part (chi_0 term) and AC part (chi_+- terms) of the map of the chi with the accumulated envelope, each with its
    own color scale; amplitude |a| and phase arg a of the oscillation at 2wP of the AC part, a = -i pi E0P^2
    (chi_+^* - chi_-) (data file `fringes`), with the contributions of chi_+ and chi_- to |a|. Horizontal lines:
    E_x and E_x +- 2wP.
    """
    d = load(data, 'maps')
    f = load(data, 'fringes')
    taus, Em = d['taus'], d['Em']
    w, Ex, wP = f['w'], float(f['Ex']), float(f['wP'])
    a, a_p, a_m = f['a'], f['a_p'], f['a_m']
    fig = plt.figure(figsize=(PAGE, 2.6))
    gs = fig.add_gridspec(1, 8, width_ratios=[2, 0.08, 0.38, 2, 0.08, 0.38, 1.1, 1.1], wspace=0.08)
    ax_dc = fig.add_subplot(gs[0])
    axes = [ax_dc] + [fig.add_subplot(gs[k], sharey=ax_dc) for k in [3, 6, 7]]
    for ax, cax, y, t in [(axes[0], gs[1], d['dc'], r'DC part ($\chi^{(3)}_0$ term)'),
                          (axes[1], gs[4], d['ac'], r'AC part ($\chi^{(3)}_\pm$ terms)')]:
        y = 1e3 * y
        pc = map_panel(ax, taus, Em, y, np.abs(y).max())
        ax.set_xticks([-4, -2, 0, 2, 4])
        ax.set_xlabel(r'delay $\tau$ (fs)')
        ax.set_title(t)
        cb = fig.colorbar(pc, cax=fig.add_subplot(cax))
        cb.ax.tick_params(direction='in')
    ax = axes[2]
    ax.plot(1e3 * np.abs(a), w, color='k', lw=1.2, label='total')
    ax.plot(1e3 * np.abs(a_p), w, color=C_PT, ls='--', lw=0.9, label=r'$\chi^{(3)}_+$')
    ax.plot(1e3 * np.abs(a_m), w, color=C_ACC, ls='--', lw=0.9, label=r'$\chi^{(3)}_-$')
    ax.set_xlim(0, 1.2)
    ax.set_xlabel(r'$|a|$ ($10^{-3}$)')
    ax.set_title('amplitude')
    ax.legend(loc='lower right', handlelength=1.2, borderaxespad=0.2, labelspacing=0.3)  # below 11 eV |a| is small
    ax = axes[3]
    ax.plot(np.unwrap(np.angle(a)) / np.pi, w, color='k', lw=1.2)
    ax.set_xlabel(r'$\arg a$ ($\pi$)')
    ax.set_title('phase')
    for ax in axes:
        for e in [Ex - 2 * wP, Ex, Ex + 2 * wP]:
            ax.axhline(e, color='gray', lw=0.5, ls=':')
    for ax in axes[2:]:
        ax.minorticks_on()
    for ax in axes[1:]:
        ax.tick_params(labelleft=False)
    ax_dc.set_ylabel('probe energy (eV)')
    ax_dc.set_ylim(Em[0], Em[-1])
    fig.savefig(os.path.join(out, 'dcac_maps.pdf'))
    plt.close(fig)


LINE_TERMS = [('strength', r'$\delta S$ term', '#2ca02c', '-.'), ('shift', r'$\delta E$ term', '#9467bd', ':'),
              ('broadening', r'$\delta\Gamma$ term', C_ACC, '-')]     # the three terms of Eq. line_change


def fig_line_fit(data, out, erange=(11.5, 14.5), layout='inset'):
    """
    Line shape of the exciton. The DC change 4 pi |E_P|^2 Im chi_0 and its fit with the differential line shape, Eq.
    line_change, with the three terms of the fit (strength, shift, broadening); Im eps = 4 pi Im chi1 at equilibrium
    and its fit with a line plus background. layout='inset': left the DC change and its fit, with the equilibrium in an
    inset, right the three terms and their sum; layout='two': left the equilibrium, right the DC change, its fit and
    the three terms.
    """
    d = load(data, 'line_fit')
    w, Ex = d['w'], float(d['Ex'])
    e = (w >= erange[0]) & (w <= erange[1])
    fig, axes = plt.subplots(1, 2, figsize=(PAGE, 2.3))

    def equilibrium(ax, small=False):
        ax.plot(w[e], 4 * np.pi * d['chi1'].imag[e], color=C_RT, lw=1.0 if small else 1.3,
                label=r'$4\pi\,\mathrm{Im}\,\chi^{(1)}$')
        ax.plot(w[e], 4 * np.pi * d['fit_eq'].imag[e], color=C_PT, ls='--', lw=0.8 if small else 1,
                label='line + background')
        ax.axvline(Ex, color='gray', lw=0.5, ls='--')
        ax.set_xlim(*erange)
        ax.set_ylabel(r'$\mathrm{Im}\,\varepsilon$')

    def transient(ax, fit=True):
        ax.plot(w[e], 4e3 * np.pi * d['dchi'].imag[e], color=C_RT, lw=1.3,
                label=r'$4\pi|E_\mathrm{P}|^2\,\mathrm{Im}\,\chi^{(3)}_0$')
        if fit:
            ax.plot(w[e], 4e3 * np.pi * d['fit'].imag[e], color=C_PT, ls='--', lw=1, label='differential line shape')

    def terms(ax):
        for key, lab, c, ls in LINE_TERMS:
            ax.plot(w[e], 4e3 * np.pi * d[key].imag[e], color=c, ls=ls, lw=1, label=lab)

    if layout == 'two':
        equilibrium(axes[0])
        axes[0].legend(loc='upper right')
        transient(axes[1])
        terms(axes[1])
        axes[1].legend(loc='lower right', fontsize=6, ncol=2)
        axes[1].set_ylabel(LAB_DIM)
    else:
        transient(axes[0])
        axes[0].set_ylabel(LAB_DIM)
        axes[0].legend(loc='upper left', frameon=True, framealpha=1, edgecolor='none', borderpad=0.2)
        ins = axes[0].inset_axes([0.69, 0.08, 0.28, 0.36])
        equilibrium(ins, small=True)
        ins.set_xticks([12, 13, 14])
        ins.tick_params(labelsize=5.5, pad=1.5)
        ins.set_ylabel(r'$\mathrm{Im}\,\varepsilon$', fontsize=6, labelpad=1)
        ins.set_title('equilibrium', fontsize=6, pad=2)
        terms(axes[1])
        axes[1].plot(w[e], 4e3 * np.pi * d['fit'].imag[e], color=C_PT, ls='--', lw=1, label='sum')
        axes[1].set_ylabel(LAB_DIM)
        axes[1].legend(loc='lower right')
    for ax in axes:
        if ax.get_ylabel() == LAB_DIM:
            ax.axhline(0, color='gray', lw=0.4)
        ax.axvline(Ex, color='gray', lw=0.6, ls='--')
        ax.set_xlabel('energy (eV)')
        ax.set_xlim(*erange)
        ax.minorticks_on()
    fig.tight_layout(w_pad=1.5)
    fig.savefig(os.path.join(out, 'line_fit.pdf'))
    plt.close(fig)


def fig_kgrid_hsex(data, out, erange=(10, 20)):
    """
    Convergence with the k grid (HSEX, 8x8x8, 12x12x12, 16x16x16): top, modulus of the spurious second order key
    chi_(1,1) vs the probe energy (log scale), inset: medians of |chi_(1,+-1)| in 10-20 eV vs n, with a guide ~ n^-3;
    bottom, Im chi_0 on the output grid of the transient response.
    """
    d = load(data, 'kgrid_hsex')
    f, w = d['freqs'], d['w']
    s = (f >= erange[0]) & (f <= erange[1])
    grids = [('kx8', 8, '#2ca02c', ':'), ('kx12', 12, C_ACC, '--'), ('kx16', 16, 'k', '-')]
    fig, axes = plt.subplots(2, 1, figsize=(COLUMN, 3.9))
    ax = axes[0]
    for g, n, c, ls in grids:
        ax.semilogy(f[s], np.abs(d[g + '_chi_11'][s]), color=c, ls=ls, lw=1.1, label=r'$%d\times%d\times%d$' % (n, n, n))
    ax.set_xlim(*erange)
    ax.set_ylim(1e-4, 2)                                             # room for the inset below the curves
    ax.set_xlabel('probe energy (eV)')
    ax.set_ylabel(r'$|\chi_{(1,1)}|$ (au)')
    ins = ax.inset_axes([0.25, 0.1, 0.33, 0.3])                    # medians vs the number of points per direction
    n = np.array([8, 12, 16])
    for key, mk, lab in [('11', 'o', r'$(1,1)$'), ('1m1', 's', r'$(1,-1)$')]:
        med = np.array([float(d[g + '_med_' + key]) for g, *_ in grids])
        ins.loglog(n, med, mk, color='k', ms=2.5, mfc='k' if key == '11' else 'w', mew=0.6, label=lab)
    nn = np.linspace(7, 18, 20)
    ins.loglog(nn, float(d['kx12_med_11']) * (nn / 12)**-3, color='gray', lw=0.6, ls='--')
    ins.set_xticks(n)
    ins.set_xticklabels(['%d' % x for x in n])
    ins.xaxis.set_minor_formatter(plt.NullFormatter())
    ins.set_xlim(7, 18)
    ins.tick_params(labelsize=5.5, pad=1.5)
    ins.text(0.95, 0.92, r'$\propto n^{-3}$', transform=ins.transAxes, ha='right', va='top', fontsize=5.5, color='gray')
    ax = axes[1]
    for g, n, c, ls in grids:
        ax.plot(w, d[g + '_chi_0'].imag / 1e2, color=c, ls=ls, lw=1.1)
    ax.axhline(0, color='gray', lw=0.4)
    ax.set_xlim(w[0], w[-1])
    ax.set_xlabel('energy (eV)')
    ax.set_ylabel(r'$\mathrm{Im}\,\chi^{(3)}_0$ ($10^2$ au)')
    ax.minorticks_on()
    fig.tight_layout(h_pad=0.8)
    fig.legend(*axes[0].get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(0.55, 0.025), ncol=3)
    fig.savefig(os.path.join(out, 'kgrid_hsex.pdf'))
    plt.close(fig)


FIGURES = {'envelope_weight': fig_envelope_weight, 'rt_setup': fig_rt_setup, 'eq_hsex': fig_eq_hsex, 'chi3_hsex': fig_chi3_hsex, 'dchi_cuts': fig_dchi_cuts,
           'maps': fig_maps, 'dcac_maps': fig_dcac_maps, 'line_fit': fig_line_fit, 'kgrid_hsex': fig_kgrid_hsex}

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Figures of the article on LiF (from the data files)')
    parser.add_argument('figures', nargs='*', help='names of the figures (default: all): %s' % ', '.join(FIGURES))
    parser.add_argument('--data', default=os.path.join(HERE, 'Data'), help='folder of the npz data files')
    parser.add_argument('--out', default=os.path.join(HERE, 'Figures'), help='output folder of the PDF files')
    args = parser.parse_args()
    out = os.path.expanduser(args.out)
    os.makedirs(out, exist_ok=True)
    for name in args.figures or FIGURES:
        FIGURES[name](args.data, out)
        print('%s.pdf' % name)

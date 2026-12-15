"""
Figures of the technical notes on LiF (Notes/main.tex), made from the runs in NL_Chi, which are on the cluster only.

Usage, on ismhpc from ~/work/LiF/Notes:

    ~/miniconda3/bin/python make_figures.py [figure ...] [--out DIR]

Without figure names all the figures are made. The jpeg files are written in DIR (default: Figures). To avoid
untracked files in the cluster copy of the repository, write them outside it (e.g. --out ~/tmp_claude/notes_figures)
and copy them to Notes/Figures on the laptop, where they are committed.
"""
import os
import glob
import argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from scipy.optimize import minimize_scalar
from scipy.interpolate import CubicSpline
from mppi import Parsers as P
from mppi import Optics as O
from mppi.Optics.Utils import time_weighted
from mppi.Utilities import Constants as Const

HERE = os.path.dirname(os.path.abspath(__file__))
NL_CHI = os.environ.get('LIF_NL_CHI', os.path.join(HERE, '..', 'NL_Chi'))   # data folder (env variable for tests)
RT_DIR = os.path.join(NL_CHI, 'kx16_nb100_NoTr_E100')    # RT pump-probe runs (YamboNL_Analysis.ipynb)
T_PROBES = [13.0, 14.5, 16.0, 17.5, 19.0]                  # probe times of the RT runs (fs)

plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'legend.fontsize': 8, 'savefig.dpi': 200,
                     'savefig.bbox': 'tight'})


def rt_id(bands, pump_int=None, t_probe=None, neg=False, level='ip'):
    # run id of the RT runs (bands as a string, e.g. '3-6'; neg: pump along -x; level 'ip' or 'hsex' (HARTREE+SEX)), as
    # in YamboNL_Analysis.ipynb
    idd = 'rt-%s-bands_%s' % (level, bands)
    if pump_int is not None:
        idd += '-EP_%s' % ('%.0e' % pump_int).replace('e+0', 'e') + ('-neg' if neg else '')
    if t_probe is not None:
        idd += '-tp_%.2f' % t_probe
    return idd + '-' + {(True, True): 'Pp', (True, False): 'P', (False, True): 'p'}[(pump_int is not None,
                                                                                       t_probe is not None)]


def load_nl(run_id):
    return P.YamboNLDBParser(os.path.join(RT_DIR, run_id, 'ndb.Nonlinear'), verbose=False)


def pump_center(run):
    # time of the maximum of the QSFIELD 5SIGMA pump envelope and its width sigma (fs), as in yambo RT_small_a
    pump = run.Efield2[0]
    wP, sigma = pump['freq_range'][0], pump['damping'] / (2 * np.sqrt(2 * np.log(2)))   # au, damping = FWHM
    t_P = pump['initial_time'] + np.pi / wP * np.rint(wP / np.pi * 5 * sigma)
    return t_P / Const.FsToAu, sigma / Const.FsToAu


def fig_rt_setup(out):
    """
    Pump field of the RT runs (6e7 kW/cm^2, bands 3-6), its envelope and the probe times.
    """
    run = load_nl(rt_id('3-6', 6e7))                                  # pump-only run (pump as Field1)
    t = np.array(run.IO_TIME_points) / Const.FsToAu
    t_P, sigma = pump_center(run)
    E0P = run.Efield2[0]['amplitude']
    f = np.exp(-(t - t_P)**2 / (2 * sigma**2))
    t_p = [load_nl(rt_id('3-6', 6e7, tp)).Efield[0]['initial_time'] / Const.FsToAu for tp in T_PROBES]

    fig, ax = plt.subplots(figsize=(6.5, 2.6))
    ax.plot(t, np.array(run.E_ext[0])[0].real / E0P, 'k', lw=0.8, label=r'pump field $E_{\mathrm{P}}(t)/E_{0\mathrm{P}}$')
    ax.plot(t, f, 'b--', lw=1, label=r'envelope $\pm f(t-t_{\mathrm{P}})$')
    ax.plot(t, -f, 'b--', lw=1)
    for tp in t_p:
        ax.axvline(tp, color='r', lw=1)
    ax.axvline(t_P, color='gray', ls=':', lw=1, label=r'pump maximum $t_{\mathrm{P}}$ = %.2f fs' % t_P)
    ax.plot([], [], 'r', lw=1, label=r'probe times $t_{\mathrm{p}}$')
    ax.set_xlim(4, 28)
    ax.set_ylim(-1.15, 1.15)
    ax.set_xlabel('time (fs)')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False)
    top = ax.twiny()                                                  # delays tau = t_p - t_P on the top axis
    top.set_xlim(ax.get_xlim())
    top.set_xticks(t_p)
    top.set_xticklabels(['%+.1f' % (tp - t_P) for tp in t_p], color='r')
    top.set_xlabel(r'delay $\tau = t_{\mathrm{p}}-t_{\mathrm{P}}$ (fs)', color='r')
    fig.savefig(os.path.join(out, 'rt_setup.jpeg'))
    plt.close(fig)
    print('rt_setup: t_P = %.3f fs, sigma = %.3f fs, tau =' % (t_P, sigma), np.round(np.array(t_p) - t_P, 3))


def rt_eps(run, ref=None, eta=0.6):
    # energy (eV) and eps along x from the delta probe of the run, minus the polarization of ref (pump-only run), with a
    # Lorentzian smoothing eta (eV)
    return O.Linear_Response(np.array(run.IO_TIME_points), run.Polarization[0], run.Efield[0],
                             pol_ref=None if ref is None else ref.Polarization[0], eta=eta)


def fig_rt_even_odd(out, t_probe=16.0, pump_int=6e7, erange=(10, 25)):
    """
    Even and odd parts in the pump field of the RT Delta eps (bands 3-6) at one probe time, from the runs with the pump
    along +x and -x.
    """
    E, eps_eq = rt_eps(load_nl(rt_id('3-6', None, 10.0)))                 # probe-only run
    ref_p, ref_m = load_nl(rt_id('3-6', pump_int)), load_nl(rt_id('3-6', pump_int, neg=True))
    run_p, run_m = load_nl(rt_id('3-6', pump_int, t_probe)), load_nl(rt_id('3-6', pump_int, t_probe, neg=True))
    eps_p, eps_m = rt_eps(run_p, ref_p)[1], rt_eps(run_m, ref_m)[1]
    even, odd = (eps_p + eps_m) / 2 - eps_eq, (eps_p - eps_m) / 2
    tau = run_p.Efield[0]['initial_time'] / Const.FsToAu - pump_center(ref_p)[0]
    s = (E >= erange[0]) & (E <= erange[1])

    fig, axes = plt.subplots(1, 2, figsize=(7, 2.6), sharex=True)
    for ax, part, lab in zip(axes, [np.real, np.imag], ['Re', 'Im']):
        ax.plot(E[s], 1e3 * part(even[s]), 'k', lw=1.2, label='even part (third order)')
        ax.plot(E[s], 1e3 * part(odd[s]), 'r--', lw=1.2, label='odd part (second order)')
        ax.axhline(0, color='gray', lw=0.5)
        ax.set_xlabel('probe energy (eV)')
        ax.set_ylabel(r'%s $\Delta\varepsilon$ ($10^{-3}$)' % lab)
        ax.set_xlim(erange)
        ax.set_xticks(np.arange(erange[0], erange[1] + 0.1, 5))
    fig.suptitle(r'pump $%s\cdot10^{%d}$ kW/cm$^2$, $\tau$ = %+.2f fs' % (('%.0e' % pump_int)[0],
                 int(np.log10(pump_int)), tau), fontsize=9, y=0.97)
    fig.tight_layout()
    fig.legend(*axes[0].get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(0.5, 0.02), ncol=2,
               frameon=False)
    fig.savefig(os.path.join(out, 'rt_even_odd.jpeg'))
    plt.close(fig)
    print('rt_even_odd: tau = %+.2f fs, max|even| %.2e, max|odd| %.2e' % (tau, np.abs(even[s]).max(),
                                                                          np.abs(odd[s]).max()))


GRIDS = {'kx8': 'kx8_nb100_NoTr_E100', 'kx12': 'kx12_nb100_NoTr_E100', 'kx16': 'kx16_nb100_NoTr_E100'}
NAME_SINE = 'pulse-E1_1e3-nlenrange_10.0-25.016-nlensteps_155-bands_3-6-damp_0.3-sin-nltime_100'
NAME_PP = 'Pp-Ep_1e3-EP_1e6-PE_1.55-nlenrange_10.0-25.016-nlensteps_155-bands_3-6-damp_0.3-sin-nltime_100'
MIX_KEYS = [(1, 0), (1, 1), (1, -1), (1, 2), (1, -2)]


def chi_kgrids(out, broadening=0.3):
    """
    chi1 (sine runs) and the mixing keys (P&p runs, pump 1e6 kW/cm^2) of the three k grids, with the a posteriori
    broadening (eV) added to the damping 0.3 eV of the dynamics. Cached in out/chi_kgrids_<broadening>.npz.
    """
    cache = os.path.join(out, 'chi_kgrids_%.2f.npz' % broadening)
    if os.path.exists(cache):
        return dict(np.load(cache))
    res = {}
    for g, folder in GRIDS.items():
        d_sine = P.YamboNLDBParser(os.path.join(NL_CHI, folder, NAME_SINE, 'ndb.Nonlinear'), verbose=False)
        d_pp = P.YamboNLDBParser(os.path.join(NL_CHI, folder, NAME_PP, 'ndb.Nonlinear'), verbose=False)
        fm = O.Xn_frequency_mixing(d_pp, X_order=(1, 2), verbose=False)
        mix = fm.compute_Xn(broadening=broadening)[0]
        res[g + '_chi1'] = O.Xn_single_frequency(d_sine, X_order=3, verbose=False).compute_Xn(broadening=broadening)[0][1]
        for key in MIX_KEYS:
            res[g + '_%d_%d' % key] = mix[key]
        res[g + '_EP'] = d_pp.Efield2[0]['amplitude']
        res['freqs'] = fm.probe_freqs * Const.HaToeV
        print('chi_kgrids: %s done' % g, flush=True)
    np.savez(cache, **res)
    return res


def fig_chi_kgrid(out, erange=(10, 25)):
    """
    Dependence on the k grid of the spurious second order key chi_(1,1) and of the third order term chi_0 at the probe
    frequency (total broadening 0.6 eV).
    """
    r = chi_kgrids(out)
    f = r['freqs']
    s = (f >= erange[0]) & (f <= erange[1])
    w = (f >= 10) & (f <= 20)
    chi0 = {g: (r[g + '_1_0'] - r[g + '_chi1']) / (r[g + '_EP']**2 / 4) for g in GRIDS}
    style = {'kx8': ('g', ':'), 'kx12': ('b', '--'), 'kx16': ('k', '-')}

    fig, axes = plt.subplots(1, 2, figsize=(7, 2.7))
    for g in GRIDS:
        c, ls = style[g]
        axes[0].plot(f[s], np.abs(r[g + '_1_1'][s]), color=c, ls=ls, lw=1.2, label=g)
        axes[1].plot(f[s], chi0[g][s].imag, color=c, ls=ls, lw=1.2, label=g)
    axes[0].set_ylabel(r'$|\chi_{(1,1)}|$ (au)')
    axes[1].set_ylabel(r'Im $\chi^{(3)}_0$ (au)')
    axes[1].axhline(0, color='gray', lw=0.5)
    for ax in axes:
        ax.set_xlabel('probe energy (eV)')
        ax.set_xlim(erange)
        ax.set_xticks(np.arange(erange[0], erange[1] + 0.1, 5))
    fig.tight_layout()
    fig.legend(*axes[1].get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(0.5, 0.02), ncol=3,
               frameon=False)
    fig.savefig(os.path.join(out, 'chi_kgrid.jpeg'))
    plt.close(fig)

    print('chi_kgrid: medians of |chi_(1,+-1)| in 10-20 eV (au) and ratios between the grids')
    for key in [(1, 1), (1, -1)]:
        med = {g: np.median(np.abs(r[g + '_%d_%d' % key][w])) for g in GRIDS}
        print('  %-7s' % str(key), ' '.join('%s %.2e' % (g, m) for g, m in med.items()),
              '  kx8/kx12 %.2f  kx12/kx16 %.2f' % (med['kx8'] / med['kx12'], med['kx12'] / med['kx16']))
    print('chi_kgrid: chi_0, |chi_g - chi_kx16|/max|chi_kx16| (mean/max) and ratio of the maxima, below/above 16 eV')
    for g in ['kx8', 'kx12']:
        for lab, sel in [('10-16', (f >= 10) & (f < 16)), ('16-21', (f >= 16) & (f <= 21))]:
            d = np.abs(chi0[g][sel] - chi0['kx16'][sel]) / np.abs(chi0['kx16'][sel]).max()
            print('  %-5s %s eV: %.2f / %.2f, ratio of the maxima %.2f' % (g, lab, d.mean(), d.max(),
                  np.abs(chi0[g][sel]).max() / np.abs(chi0['kx16'][sel]).max()))


SCAN39 = 'nlenrange_10.0-25.113-nlensteps_39'                  # 39 frequencies of the test grid (step wP/4)
NAMES_PUMP_KX12 = {1e6: NAME_PP,
                   4e6: 'Pp-Ep_1e3-EP_4e6-PE_1.55-nlenrange_10.0-25.016-nlensteps_155-bands_3-6-damp_0.3-sin-nltime_100',
                   1.6e7: 'Pp-Ep_1e3-EP_1.6e7-PE_1.55-%s-bands_3-6-damp_0.3-sin-nltime_100' % SCAN39,
                   6.4e7: 'Pp-Ep_1e3-EP_6.4e7-PE_1.55-%s-bands_3-6-damp_0.3-sin-nltime_100' % SCAN39,
                   2.56e8: 'Pp-Ep_1e3-EP_2.56e8-PE_1.55-%s-bands_3-6-damp_0.3-sin-nltime_100' % SCAN39}


def chi_pumps_kx12(out):
    """
    Third order terms extracted from the kx12 P&p runs with the pump intensities of NAMES_PUMP_KX12 (no a posteriori
    broadening: the runs above 4e6 kW/cm^2 have only 39 frequencies). The runs not yet done are skipped. Cached in
    out/chi_pumps_kx12.npz: the intensities already in the cache are not computed again.
    """
    cache = os.path.join(out, 'chi_pumps_kx12.npz')
    res = dict(np.load(cache)) if os.path.exists(cache) else {}
    folder = os.path.join(NL_CHI, GRIDS['kx12'])
    todo = {I: name for I, name in NAMES_PUMP_KX12.items() if '%.1e_chi0' % I not in res
            and os.path.exists(os.path.join(folder, name, 'ndb.Nonlinear'))}
    if not todo:
        return res
    d_sine = P.YamboNLDBParser(os.path.join(folder, NAME_SINE, 'ndb.Nonlinear'), verbose=False)
    sf = O.Xn_single_frequency(d_sine, X_order=3, verbose=False)
    chi1, f1 = sf.compute_Xn()[0][1], sf.fields_freqs * Const.HaToeV
    for I, name in todo.items():
        d = P.YamboNLDBParser(os.path.join(folder, name, 'ndb.Nonlinear'), verbose=False)
        fm = O.Xn_frequency_mixing(d, X_order=(1, 2), verbose=False)
        mix = fm.compute_Xn()[0]
        f = fm.probe_freqs * Const.HaToeV
        idx = np.array([np.argmin(np.abs(f1 - x)) for x in f])
        assert np.allclose(f1[idx], f, atol=1e-6)
        EP = d.Efield2[0]['amplitude']
        tag = '%.1e' % I
        res[tag + '_freqs'] = f
        res[tag + '_chi0'] = (mix[(1, 0)] - chi1[idx]) / (EP**2 / 4)
        res[tag + '_chip'] = mix[(1, 2)]
        res[tag + '_chim'] = mix[(1, -2)]
        print('chi_pumps_kx12: pump %.1e done (E0P %.3e au, %d frequencies)' % (I, EP, len(f)), flush=True)
    np.savez(cache, **res)
    return res


def fig_chi_pump(out, erange=(10, 25)):
    """
    Third order term chi_0 extracted with different pump intensities (kx12, damping 0.3 eV) and its change w.r.t. the
    lowest intensity: the fifth order terms, projected on chi_0, change it proportionally to the intensity.
    """
    r = chi_pumps_kx12(out)
    ref, f = r['1.0e+06_chi0'], r['1.0e+06_freqs']
    w = (f >= 10) & (f <= 20)
    norm = np.abs(ref[w]).max()
    style = {'1.0e+06': ('k', '-', None), '4.0e+06': ('b', '--', None), '1.6e+07': ('r', 'none', 'o'),
             '6.4e+07': ('m', 'none', 's'), '2.6e+08': ('g', 'none', '^')}
    label = {'1.0e+06': r'$10^6$', '4.0e+06': r'$4\cdot10^6$', '1.6e+07': r'$1.6\cdot10^7$',
             '6.4e+07': r'$6.4\cdot10^7$', '2.6e+08': r'$2.56\cdot10^8$'}

    fig, axes = plt.subplots(1, 2, figsize=(7, 2.7))
    for tag, (c, ls, m) in style.items():
        if tag + '_chi0' not in r:
            continue
        x, y = r[tag + '_freqs'], r[tag + '_chi0']
        s = (x >= erange[0]) & (x <= erange[1])
        axes[0].plot(x[s], y[s].imag, color=c, ls=ls, marker=m, ms=3, lw=1.2, label=label[tag] + ' kW/cm$^2$')
        if tag != '1.0e+06':
            idx = np.array([np.argmin(np.abs(f - xx)) for xx in x])
            d = 100 * np.abs(y - ref[idx]) / norm
            axes[1].plot(x[s], d[s], color=c, ls='-' if m else ls, marker=m, ms=3, lw=1)
            ww = (x >= 10) & (x <= 20)
            rel = np.abs(y - ref[idx]) / np.abs(ref[idx])
            print('chi_pump: %s, chi_0 change w.r.t. 1e6 in 10-20 eV: mean %.2f%% of the max, median relative %.2f%%'
                  % (tag, d[ww].mean(), 100 * np.median(rel[ww])))
            for key in ['chip', 'chim']:
                rk = np.abs(r[tag + '_' + key] - r['1.0e+06_' + key][idx]) / np.abs(r['1.0e+06_' + key][idx])
                print('          %s: median relative change %.2f%%' % (key, 100 * np.median(rk[ww])))
    axes[0].set_ylabel(r'Im $\chi^{(3)}_0$ (au)')
    axes[0].axhline(0, color='gray', lw=0.5)
    axes[1].set_ylabel(r'$|\chi^{(3)}_0-\chi^{(3)}_0(10^6)|$ (% of the max)')
    for ax in axes:
        ax.set_xlabel('probe energy (eV)')
        ax.set_xlim(erange)
        ax.set_xticks(np.arange(erange[0], erange[1] + 0.1, 5))
    fig.tight_layout()
    fig.legend(*axes[0].get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(0.5, 0.02), ncol=5,
               frameon=False)
    fig.savefig(os.path.join(out, 'chi_pump.jpeg'))
    plt.close(fig)


HB = Const.Planck_reduced_ev_fs      # hbar (eV fs)
WP_NL = 1.55                          # pump frequency of the yambo_nl runs (eV)


def invint_correction(freqs, chi, dt=0.01):
    # removes the effects of the INVINT integrator of the yambo_nl runs (time step dt, fs) from chi on the grid freqs (eV)
    # of the output polarization: chi(w_eff) exp(-i w_eff dt/2), w_eff = (2 hbar/dt) arctan(w dt/2 hbar) (red shift of
    # the resonances and delay dt/2 of the fields)
    weff = 2 * HB / dt * np.arctan(freqs * dt / (2 * HB))
    chi = np.asarray(chi) * np.exp(-1j * freqs / HB * dt / 2)
    return np.array([np.interp(weff, freqs, y.real) + 1j * np.interp(weff, freqs, y.imag)
                     for y in chi.reshape(-1, chi.shape[-1])]).reshape(chi.shape)


def cranknic_correction(freqs, chi, dt=0.01):
    # removes the static energy map of the CRANKNIC integrator of the yambo_nl runs (time step dt, fs) from chi on the
    # grid freqs (eV): chi(w_eff), w_eff = (2 hbar/dt) arctan(w dt/2 hbar) (no delay of the fields, unlike INVINT)
    weff = 2 * HB / dt * np.arctan(freqs * dt / (2 * HB))
    chi = np.asarray(chi)
    return np.array([np.interp(weff, freqs, y.real) + 1j * np.interp(weff, freqs, y.imag)
                     for y in chi.reshape(-1, chi.shape[-1])]).reshape(chi.shape)


HSEX_CHI = 'nlenrange_7.85-20.250-nlensteps_128-bands_3-6-damp_0.6-cn-nltime_40'   # HSEX chi runs (CRANKNIC)
HSEX_CHI_LOW = 'nlenrange_5.525-8.238-nlensteps_28-bands_3-6-damp_0.6-cn-nltime_40'  # same, low probe frequencies
HSEX_LOW_TRANGE = [18.65, 40.]      # fit window (fs) of the low runs: the automatic one of the 128-frequency runs
HSEX_LOW_COMMON = 4                 # last 4 frequencies of the low runs (7.85-8.14 eV) = first 4 of the 128-frequency runs
_tr_hsex = {}


def _hsex_runs(folder, name, Trange=None):
    # mixing keys (P&p run) and chi1 (sine run) of a pair of HSEX chi runs, probe frequencies (eV), pump E0P (au) and wP (eV)
    sine, pp = [P.YamboNLDBParser(os.path.join(folder, run + name, 'ndb.Nonlinear'), verbose=False)
                for run in ['hsex-pulse-E1_1e3-', 'hsex-Pp-Ep_1e3-EP_1e6-PE_1.55-']]
    kw = {} if Trange is None else dict(Trange=Trange)
    fm = O.Xn_frequency_mixing(pp, X_order=(1, 2), verbose=False, **kw)
    sf = O.Xn_single_frequency(sine, X_order=3, verbose=False)
    if not np.allclose(fm.probe_freqs, sf.fields_freqs, rtol=1e-5, atol=0.):
        raise ValueError('sine and P&p runs with different probe frequencies: %s' % name)
    return (fm.probe_freqs * Const.HaToeV, fm.compute_Xn()[0], sf.compute_Xn()[0][1], fm.pump['amplitude'],
            fm.pump_freq * Const.HaToeV)


def chi_hsex(grid='kx16', keys=False, low=True):
    # Transient_Response of the HARTREE+SEX chi (bands 3-6, damping 0.6 eV in the dynamics, CRANKNIC 0.01 fs, pump 1e6
    # kW/cm^2) on the k grid `grid` (kx16 for all the comparisons; kx8 and kx12 for the k convergence, collisions computed
    # on each grid), read once. Probe frequencies: the 128 of the runs 7.85-20.15 eV (automatic fit window) and, with
    # low=True, the 24 below them of the low runs 5.525-7.75 eV (fit window HSEX_LOW_TRANGE; their 4 frequencies in common
    # with the 128-frequency runs are a check of the join and are dropped): 152 frequencies 5.525-20.15 eV on the same
    # lattice 7.85 + k wP/16, output grid of the transient response 8.625-17.05 eV (10.95-17.05 eV with low=False).
    # With keys=True it returns also the mixing keys (chi_(1,+-1) included) and chi1 of the sine run on the probe grid,
    # with no correction
    if (grid, low) not in _tr_hsex:
        folder = os.path.join(NL_CHI, GRIDS[grid])
        f, mix, chi1, E0P, wP = _hsex_runs(folder, HSEX_CHI)
        if low:
            fl, mixl, chi1l, E0Pl, wPl = _hsex_runs(folder, HSEX_CHI_LOW, Trange=HSEX_LOW_TRANGE)
            n = HSEX_LOW_COMMON
            if not (np.allclose(fl[-n:], f[:n], rtol=1e-6, atol=0.) and np.isclose(E0Pl, E0P) and np.isclose(wPl, wP)):
                raise ValueError('the low HSEX chi runs do not match the 128-frequency runs on %s' % grid)
            dev = max([np.abs(chi1l[-n:] - chi1[:n]).max() / np.abs(chi1).max()] +
                      [np.abs(mixl[k][-n:] - mix[k][:n]).max() / np.abs(mix[k]).max() for k in mix if k[0] == 1])
            print('chi_hsex %s: low runs joined, max deviation at the %d common frequencies %.1e of the max' % (grid, n, dev),
                  flush=True)
            f = np.r_[fl[:-n], f]
            chi1 = np.r_[chi1l[:-n], chi1]
            mix = {k: np.r_[mixl[k][:-n], mix[k]] for k in mix if k in mixl}
        tr = O.Transient_Response(f, chi1, {k: v for k, v in mix.items() if k[0] == 1}, E0P, wP, centrosymmetric=True,
                                  verbose=False)
        _tr_hsex[grid, low] = (tr, mix, chi1)
    return _tr_hsex[grid, low] if keys else _tr_hsex[grid, low][0]


def hsex_kgrid_data(erange=(10, 20), window=(11, 17)):
    """
    k convergence at the HSEX level (Appendix B of the article; section "k convergence at the HSEX level" of
    NL-Chi_Analysis.ipynb), kx8, kx12, kx16. On the probe grid freqs (eV): the spurious second order keys chi_(1,+-1)
    (au, no correction: only their modulus is used), chi1 and the third order term chi_(1,0) - chi1 of the P&p run, and
    1 + 4 pi chi1 with the CRANKNIC correction; on the output grid w of the transient response: chi_0, chi_+, chi_-
    (CRANKNIC correction, au). Also the pump amplitude E0P of the chi runs (au), the medians of |chi_(1,+-1)| in erange
    and window and the grid spacings dk = 1/n (n = 8, 12, 16).
    """
    res = {}
    for g in GRIDS:
        tr, mix, chi1 = chi_hsex(g, keys=True)
        f, w, comp = tr.freqs, tr.w, tr.components()
        res.update({g + '_chi_11': mix[(1, 1)], g + '_chi_1m1': mix[(1, -1)], g + '_chi1': chi1,
                    g + '_chi3_10': mix[(1, 0)] - chi1, g + '_eps': 1 + 4 * np.pi * cranknic_correction(f, chi1),
                    g + '_chi_0': cranknic_correction(w, comp['chi_0']), g + '_chi_p': cranknic_correction(w, comp['chi_+']),
                    g + '_chi_m': cranknic_correction(w, comp['chi_-']), g + '_E0P': tr.E0P})
        for lab, (a, b) in [('', erange), ('_window', window)]:
            s = (f >= a) & (f <= b)
            res[g + '_med_11' + lab] = np.median(np.abs(mix[(1, 1)][s]))
            res[g + '_med_1m1' + lab] = np.median(np.abs(mix[(1, -1)][s]))
        print('hsex_kgrid: %s |chi_(1,1)|, |chi_(1,-1)| medians in %g-%g eV %.3e %.3e, max of Im eps at the grid point %.3f eV' % (
            g, *erange, res[g + '_med_11'], res[g + '_med_1m1'], f[np.argmax(res[g + '_eps'].imag)]), flush=True)
    res.update(freqs=f, w=w, dk=np.array([1 / 8, 1 / 12, 1 / 16]), grids=np.array(list(GRIDS)), erange=np.array(erange),
               window=np.array(window))
    return res


def fig_eq_hsex(out, erange=(8, 20)):
    """
    Equilibrium eps with HARTREE+SEX: RT probe-only run (smoothing 0.6 eV) vs 1 + 4 pi chi1 of the HSEX chi runs (damping
    0.6 eV, CRANKNIC correction), with the IP RT probe-only run for reference.
    """
    tr = chi_hsex()
    f = tr.freqs
    E, eq = rt_eps(load_nl(rt_id('3-6', None, 10.0, level='hsex')))
    E_ip, eq_ip = rt_eps(load_nl(rt_id('3-6', None, 10.0)))
    eps = {lab: 1 + 4 * np.pi * c for lab, c in [('no correction', tr.chi1),
                                                ('CRANKNIC correction', cranknic_correction(f, tr.chi1))]}
    ref = np.interp(f, E, eq.real) + 1j * np.interp(f, E, eq.imag) - 1
    for lab, y in eps.items():
        print('eq_hsex: 1 + 4 pi chi1 (%s) vs eps_eq of the RT probe-only run: in 10-20 eV rel. rms %.4f, ratio of the '
              'maxima %.3f; best shift of the edge (11-13.5 eV) %+.3f eV' % ((lab,) + compare(f, y - 1, ref, (10, 20))[:2]
                                                                            + compare(f, y - 1, ref, (11, 13.5))[2:]))
    s, s_ip = (E >= erange[0]) & (E <= erange[1]), (E_ip >= erange[0]) & (E_ip <= erange[1])
    fig, axes = plt.subplots(1, 2, figsize=(7, 2.6))
    for ax, part, lab in zip(axes, [np.imag, np.real], ['Im', 'Re']):
        ax.plot(E_ip[s_ip], part(eq_ip[s_ip]), color='gray', ls=':', lw=1, label='RT, IP')
        ax.plot(E[s], part(eq[s]), 'k', lw=1.2, label='RT, HSEX')
        ax.plot(f, part(eps['CRANKNIC correction']), 'r--', lw=1, label=r'$1+4\pi\chi^{(1)}$, HSEX')
        ax.set_xlabel('energy (eV)')
        ax.set_ylabel(r'%s $\varepsilon$' % lab)
        ax.set_xlim(*erange)
    axes[0].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'eq_hsex.jpeg'))
    plt.close(fig)


def fig_chi3(out, level='ip'):
    """
    The three third order terms chi_0, chi_+, chi_- on the output grid of the transient response, as they enter the
    comparison with the RT results: IP (kx16, pump 1e6 kW/cm^2, total broadening 0.6 eV, INVINT correction) or HSEX
    (level='hsex': kx16, damping 0.6 eV, CRANKNIC correction). Imaginary parts, atomic units.
    """
    if level == 'hsex':
        tr, correction, name = chi_hsex(), cranknic_correction, 'chi3_hsex'
    else:
        r = chi_kgrids(out)
        tr = O.Transient_Response(r['freqs'], r['kx16_chi1'], {key: r['kx16_%d_%d' % key] for key in MIX_KEYS},
                                  r['kx16_EP'], WP_NL, centrosymmetric=True, verbose=False)
        correction, name = invint_correction, 'chi3_ip'
    w, comp = tr.w, tr.components()
    labels = {'chi_0': r'$\chi^{(3)}_0$', 'chi_+': r'$\chi^{(3)}_+$', 'chi_-': r'$\chi^{(3)}_-$'}
    print('%s: output grid %.2f-%.2f eV (%d points)' % (name, w[0], w[-1], len(w)))
    lines = {}
    if level == 'hsex':
        # exciton: maximum of Im chi1 (corrected) on the output grid; dashed lines at the resonances of each term (E_x for
        # chi_0, E_x + 2wP for chi_+, E_x - 2wP for chi_-), dotted at E_x for chi_+-
        chi1 = correction(w, np.interp(w, tr.freqs, tr.chi1.real) + 1j * np.interp(w, tr.freqs, tr.chi1.imag))
        Ex = w[np.argmax(chi1.imag)]
        lines = {'chi_0': [(Ex, '--')], 'chi_+': [(Ex, ':'), (Ex + 2 * tr.wP, '--')],
                 'chi_-': [(Ex, ':'), (Ex - 2 * tr.wP, '--')]}
        print('  exciton (maximum of Im chi1) %.2f eV, E_x + 2wP %.2f eV, E_x - 2wP %.2f eV' % (Ex, Ex + 2 * tr.wP,
                                                                                               Ex - 2 * tr.wP))
    fig, axes = plt.subplots(1, 3, figsize=(7, 2.4), sharex=True)
    for ax, key in zip(axes, labels):
        for x, ls in lines.get(key, []):
            ax.axvline(x, color='k', lw=0.7, ls=ls)
        y = correction(w, comp[key]).imag
        i, j = np.argmax(y), np.argmin(y)
        print('  %-5s Im: max %+.3e au at %.2f eV, min %+.3e au at %.2f eV' % (key, y[i], w[i], y[j], w[j]))
        ax.plot(w, y / 1e2, 'r', lw=1)
        ax.axhline(0, color='gray', lw=0.5)
        ax.set_title(labels[key], fontsize=10)
        ax.set_xlabel('energy (eV)')
        ax.set_xlim(w[0], w[-1])
    axes[0].set_ylabel(r'Im $\chi$ ($10^2$ au)')
    fig.tight_layout()
    fig.savefig(os.path.join(out, name + '.jpeg'))
    plt.close(fig)


def dchi_local(tr, taus, E0P, sigma, wP):
    """
    As tr.dchi(taus, E0P, pump='accumulated', sigma=sigma, wP=wP) of the MPPI Transient_Response tr, with the local weight
    f^2(tau+t) (the pump acts at the emission time; not in MPPI, the notes quote its result): each third order term is
    weighted in time on the probe grid of the runs and read on the output grid tr.w.
    """
    f, n = tr.freqs / Const.HaToeV, int(round(2 * tr.wP / tr.step))
    chi0 = (tr.keys[(1, 0)] - tr.chi1) / (tr.E0P**2 / 4)
    out = []
    for tau in taus:
        W = lambda t: np.exp(-((tau * Const.FsToAu + np.maximum(t, 0)) / (sigma * Const.FsToAu))**2)
        ph = np.exp(-2j * wP / HB * tau)
        out.append(E0P**2 / 4 * (time_weighted(f, chi0, W)[n:-n] - time_weighted(f, tr.keys[(1, 2)], W)[:-2 * n] * ph
                                 - time_weighted(f, tr.keys[(1, -2)], W)[2 * n:] / ph))
    return tr.w, np.array(out)


def compare(w, y, ref, erange):
    # rel. rms distance, ratio of the maxima of the moduli and best rigid shift (eV, > 0 to the right) of the complex
    # spectrum y(w) w.r.t. ref(w) in erange
    s = (w >= erange[0]) & (w <= erange[1])
    shifted = lambda a: np.interp(w[s] - a, w, y.real) + 1j * np.interp(w[s] - a, w, y.imag)
    shift = minimize_scalar(lambda a: np.sum(np.abs(shifted(a) - ref[s])**2), bounds=(-1, 1), method='bounded').x
    return (np.linalg.norm(y[s] - ref[s]) / np.linalg.norm(ref[s]), np.abs(y[s]).max() / np.abs(ref[s]).max(), shift)


def rt_even(pump_int, level='ip', t_probes=T_PROBES):
    """
    Even part in the pump field of the RT Delta eps (bands 3-6) at the probe times t_probes, from the runs with the pump
    along +x and -x. Returns the energies (eV), eps_eq of the probe-only run, the list of the even parts, the delays
    (fs), t_P and sigma (fs), E0P (au) and the pump frequency (eV).
    """
    E, eps_eq = rt_eps(load_nl(rt_id('3-6', None, 10.0, level=level)))
    ref_p, ref_m = load_nl(rt_id('3-6', pump_int, level=level)), load_nl(rt_id('3-6', pump_int, neg=True, level=level))
    t_P, sigma = pump_center(ref_p)
    pump = ref_p.Efield2[0]
    even, taus = [], []
    for tp in t_probes:
        run_p, run_m = load_nl(rt_id('3-6', pump_int, tp, level=level)), load_nl(rt_id('3-6', pump_int, tp, True, level))
        even.append((rt_eps(run_p, ref_p)[1] + rt_eps(run_m, ref_m)[1]) / 2 - eps_eq)
        taus.append(run_p.Efield[0]['initial_time'] / Const.FsToAu - t_P)
    return E, eps_eq, even, taus, t_P, sigma, pump['amplitude'], pump['freq_range'][0] * Const.HaToeV


def fig_dchi_rt(out, pump_int=6e7, erange=(13.6, 21.3), name='dchi_rt', level='ip'):
    """
    Transient spectrum Delta eps at the five probe times: RT response (even part in the pump field, bands 3-6) vs
    4 pi dchi from the kx16 chi (total broadening 0.6 eV, INVINT correction) with the envelope at the probe time and
    with the accumulated envelope. For a pump different from 6e7 kW/cm^2 (beyond the third order) only the accumulated
    envelope is plotted, and the RT response is also compared (printed numbers) with the third order RT response, the
    even part at 6e7 rescaled by pump_int/6e7. With level='hsex' the RT runs and the chi are at the HARTREE+SEX level
    (chi of chi_hsex, damping 0.6 eV in the dynamics, CRANKNIC correction; no local weight).
    """
    E, eps_eq, even, taus, t_P, sigma, E0P, wP = rt_even(pump_int, level)
    if pump_int != 6e7:
        third = [y * pump_int / 6e7 for y in rt_even(6e7, level)[2]]
        lab_rt = 'RT (even part)'
    else:
        third, lab_rt = None, 'RT, third order (even part)'

    if level == 'hsex':
        tr, correction, model_names = chi_hsex(), cranknic_correction, ['probe time', 'accumulated']
    else:
        # chi of the kx16 grid, total broadening 0.6 eV
        r = chi_kgrids(out)
        tr = O.Transient_Response(r['freqs'], r['kx16_chi1'], {key: r['kx16_%d_%d' % key] for key in MIX_KEYS},
                                  r['kx16_EP'], WP_NL, centrosymmetric=True, verbose=False)
        correction, model_names = invint_correction, ['probe time', 'local', 'accumulated']
    f = tr.freqs
    models = {'probe time': ('r', '--', 'envelope at the probe time'), 'accumulated': ('b', '-', 'accumulated envelope')}
    deps = {}
    for m in model_names:
        # the phases use the RT pump frequency wP, the shifted grids the one of the yambo_nl runs
        w, d = dchi_local(tr, taus, E0P, sigma, wP) if m == 'local' else tr.dchi(taus, E0P, pump=m, sigma=sigma, wP=wP)
        deps[m] = 4 * np.pi * correction(w, d)
    rt = [np.interp(w, E, y.real) + 1j * np.interp(w, E, y.imag) for y in even]
    print('%s: pump %.1e kW/cm^2, E0P %.4e au (%.4f times the yambo_nl pump, sqrt(I ratio) %.4f), wP %.3f eV, '
          't_P %.3f fs, sigma %.3f fs' % (name, pump_int, E0P, E0P / tr.E0P, np.sqrt(pump_int / 1e6), wP, t_P, sigma))
    if level != 'hsex':
        eq = np.interp(f, E, eps_eq.real) + 1j * np.interp(f, E, eps_eq.imag) - 1
        for lab, c in [('no correction', tr.chi1), ('INVINT correction', invint_correction(f, tr.chi1))]:
            print('dchi_rt: 4 pi chi1 (%s) vs eps_eq - 1 of the RT probe-only run: in 10-25 eV rel. rms %.3f, ratio of '
                  'the maxima %.3f; best shift of the edge (12-17.3 eV) %+.3f eV' % ((lab,) + compare(f, 4 * np.pi * c,
                  eq, (10, 25))[:2] + compare(f, 4 * np.pi * c, eq, (12, 17.3))[2:]))
    for win in [erange] + (HSEX_WINDOWS[1:] if level == 'hsex' else []):
        print('%s: chi vs RT even part in %.1f-%.1f eV: rel. rms / ratio of the maxima / best shift (eV)'
              % ((name,) + tuple(win)))
        for k, tau in enumerate(taus):
            print('  tau %+.2f fs | ' % tau + ' | '.join('%s %.2f / %.2f / %+.2f' % ((m,) + compare(w, deps[m][k], rt[k],
                                                                                                  win)) for m in deps))
    if third is not None:
        rt3 = [np.interp(w, E, y.real) + 1j * np.interp(w, E, y.imag) for y in third]
        print('%s: RT third order (6e7 x %d) vs RT %.0e and accumulated chi vs RT third order: rel. rms / ratio of '
              'the maxima / best shift (eV)' % (name, round(pump_int / 6e7), pump_int))
        for k, tau in enumerate(taus):
            print('  tau %+.2f fs | third order vs RT %.2f / %.2f / %+.2f | chi vs third order %.2f / %.2f / %+.2f'
                  % ((tau,) + compare(w, rt3[k], rt[k], erange) + compare(w, deps['accumulated'][k], rt3[k], erange)))

    if third is not None:
        models = {'accumulated': models['accumulated']}
    s = (E >= w[0]) & (E <= w[-1])
    fig, axes = plt.subplots(len(taus), 2, figsize=(7, 1.75 * len(taus)), sharex=True)
    for k, tau in enumerate(taus):
        for ax, part, lab in zip(axes[k], [np.real, np.imag], ['Re', 'Im']):
            ax.plot(E[s], 1e3 * part(even[k][s]), 'k', lw=1.2, label=lab_rt)
            for m, (c, ls, ml) in models.items():
                ax.plot(w, 1e3 * part(deps[m][k]), color=c, ls=ls, lw=1, label=r'from the $\chi$, ' + ml)
            ax.axhline(0, color='gray', lw=0.5)
            ax.set_ylabel(r'%s $\Delta\varepsilon$ ($10^{-3}$)' % lab)
            ax.text(0.02, 0.92, r'$\tau$ = %+.2f fs' % tau, transform=ax.transAxes, va='top', fontsize=8)
    for ax in axes[-1]:
        ax.set_xlabel('probe energy (eV)')
        ax.set_xlim(*(HSEX_WINDOW if level == 'hsex' else (13, 22)))
    fig.tight_layout()
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(0.5, 0.005),
               ncol=len(models) + 1, frameon=False)
    fig.savefig(os.path.join(out, name + '.jpeg'))
    plt.close(fig)


DAVIDE_DIR = os.path.join(NL_CHI, 'Davide_data', '20250312_Report_simulations_data_kx16_ball')
DAVIDE_FILE = 'o-abs_0-50eV_sm0.6eV.YPP-eps_along_E'


def ypp_fields(fname):
    # (initial time (fs), width (fs), frequency (eV), intensity (kW/cm^2)) of the fields (probe, pump) in the header of a
    # ypp file
    hdr = [l for l in open(fname) if l.startswith('#')]
    get = lambda key: [float(l.split(':')[1].split()[0]) for l in hdr if '[FIELDs] ' + key in l]
    return list(zip(get('Initial time'), get('Width'), get('Frequency range'), get('Intensity')))


def load_davide(prefix='td-hsex-cv-ber'):
    """
    RT runs of D. Sangalli of the set prefix (ypp spectra, smoothing 0.6 eV), sorted by the delay tau = t_p - t_P:
    energies (eV), eps along x (n_delays, n_energies) and delays (fs). The first one (-10.66 fs) is the reference.
    """
    folders = glob.glob(os.path.join(DAVIDE_DIR, prefix + '*delta*fs*'))
    t_p = np.array([ypp_fields(os.path.join(f, DAVIDE_FILE))[0][0] for f in folders])
    t_start, sigma, wP, _ = ypp_fields(os.path.join(folders[0], DAVIDE_FILE))[1]
    t_P = t_start + np.pi * HB / wP * np.rint(wP / (np.pi * HB) * 5 * sigma)   # maximum of the QSFIELD 5SIGMA pump
    # one file of the HSEX set starts with a stray 'ok' line
    data = [np.loadtxt(os.path.join(folders[i], DAVIDE_FILE), comments=['#', 'ok']) for i in np.argsort(t_p)]
    return data[0][:, 0], np.array([d[:, 4] + 1j * d[:, 1] for d in data]), np.sort(t_p) - t_P


def highpass(y, t, s=0.55):
    # y (delays, energies) minus its Gaussian smoothing in the delay t (width s, fs): removes the part that follows the
    # pump envelope and keeps the oscillations at 2wP (the smoothing keeps exp(-(2 wP s)^2/2) = 3% of them)
    K = np.exp(-(t[:, None] - t[None, :])**2 / (2 * s**2))
    return y - (K @ y) / K.sum(1)[:, None]


_hsex_ac = {}


def hsex_ac_data():
    """
    Data of the figures maps_hsex, ac_hsex and ac_traces_hsex (HSEX, pump 6e9 kW/cm^2), computed once: Im Delta eps of
    the RT runs of D. Sangalli (bands 3-12, pump along +x only) and of the HSEX chi (bands 3-6, accumulated envelope,
    pump of the RT runs) at the same delays; AC part of the chi (chi_+- terms only) with the two envelope models; RT
    after the high-pass in the delay; complex amplitude a(w) of the 2wP component, y = f^2(tau) Re[a e^{2i wP tau}].
    """
    if _hsex_ac:
        return _hsex_ac
    E, eps, taus_all = load_davide()
    taus = taus_all[1:]
    tr = chi_hsex(low=False)    # RT of D. Sangalli from 10 eV: 128-frequency chi only
    w = tr.w
    pump = load_nl(rt_id('3-6', 6e9, level='hsex'))                   # pump of the RT runs (our pump-only run)
    E0P, sigma, wP = pump.Efield2[0]['amplitude'], pump_center(pump)[1], pump.Efield2[0]['freq_range'][0] * Const.HaToeV
    tr_ac = O.Transient_Response(tr.freqs, tr.chi1, {(1, 0): tr.chi1, (1, 2): tr.keys[(1, 2)], (1, -2): tr.keys[(1, -2)]},
                                 tr.E0P, tr.wP, verbose=False)        # chi_0 = 0: only the chi_+- terms

    def im_deps(t, trr, model='accumulated'):
        _, d = trr.dchi(t, E0P, pump=model, sigma=sigma, wP=wP)
        return (4 * np.pi * cranknic_correction(w, d)).imag

    # maps: change w.r.t. the reference delay, the chi on a 0.02 eV grid (cubic spline), 11-17 eV
    Em = np.arange(w[0], w[-1] + 1e-9, 0.02)
    Em = Em[(Em >= 11) & (Em <= 17)]
    full = CubicSpline(w, im_deps(taus_all, tr), axis=1)(Em)
    d = dict(Em=Em, taus=taus, w=w, sigma=sigma, wP=wP, dim_chi=full[1:] - full[0],
             dim_rt=np.array([np.interp(Em, E, y - eps[0].imag) for y in eps[1:].imag]))
    # oscillations at 2wP on the output grid w
    d['hp_rt'] = highpass(np.array([np.interp(w, E, y - eps[0].imag) for y in eps[1:].imag]), taus)
    d['ac'] = {m: im_deps(taus, tr_ac, m) for m in ['probe time', 'accumulated']}
    d['taus_fine'] = np.arange(taus[0], taus[-1] + 1e-9, 0.02)
    d['ac_fine'] = {m: im_deps(d['taus_fine'], tr_ac, m) for m in ['probe time', 'accumulated']}
    W2 = 2 * wP / HB                                                    # 2 wP (rad/fs)

    def demod(y, sel=None):
        # complex amplitude a(w) of the 2wP component, fit of f^2 Re[a e^{2i wP tau}] on the delays sel (|tau| < 6 fs)
        sel = np.abs(taus) < 6 if sel is None else sel
        g = np.exp(-taus[sel]**2 / sigma**2)
        return 2 * (y[sel] * (g * np.exp(-1j * W2 * taus[sel]))[:, None]).sum(0) / (g**2).sum()

    ac, hp_ac = d['ac']['accumulated'], highpass(d['ac']['accumulated'], taus)
    d['a_rt'], d['a_chi'] = demod(d['hp_rt']), demod(ac)
    a_hp, a_full = demod(hp_ac), demod(highpass(im_deps(taus, tr), taus))
    big = np.abs(d['a_chi']) > 0.5 * np.abs(d['a_chi']).max()

    # printed numbers
    s, m3 = (w >= 11) & (w <= 17), np.abs(taus) < 3
    wins = {'all': np.ones(len(taus), bool), 'tau < -1.5': taus < -1.5, '|tau| < 1.5': np.abs(taus) < 1.5,
            'tau > 1.5': taus > 1.5}
    rel = lambda x, y, m: np.linalg.norm((x - y)[m][:, s]) / np.linalg.norm(y[m][:, s])
    print('hsex_ac: %d delays %.2f..%.2f fs, E0P %.4e au, sigma %.3f fs, wP %.3f eV' % (len(taus), taus[0], taus[-1], E0P,
                                                                                      sigma, wP))
    print('maps, Delta Im eps in 11-17 eV, RT vs chi: rel. rms / ratio of the maxima RT/chi: ' + ' | '.join(
          '%s %.2f / %.2f' % (k, np.linalg.norm(d['dim_rt'][m] - d['dim_chi'][m]) / np.linalg.norm(d['dim_chi'][m]),
                              np.abs(d['dim_rt'][m]).max() / np.abs(d['dim_chi'][m]).max()) for k, m in wins.items()))
    print('filter on the chi map (|tau| < 3 fs): rel. rms w.r.t. the AC part %.3f (high-pass of the AC part), %.3f '
          '(high-pass of the full map); 2wP amplitude kept %.3f, phase changed by <= %.3f rad' % (
          rel(hp_ac, ac, m3), rel(highpass(im_deps(taus, tr), taus), ac, m3), np.median(np.abs(a_full / d['a_chi'])[big]),
          np.abs(np.angle(a_full / d['a_chi'])[big]).max()))
    print('RT high-pass vs chi AC part (|tau| < 3 fs): rel. rms %.2f, ratio of the maxima %.2f' % (
          rel(d['hp_rt'], ac, m3), np.abs(d['hp_rt'][m3][:, s]).max() / np.abs(ac[m3][:, s]).max()))
    print('2wP component:  w (eV) | |a| RT | |a| chi | RT/chi (same filter) | arg a RT - chi (rad)')
    for wi in [12.3, 12.9, 13.5, 13.95, 14.6, 15.0, 15.5, 16.0, 16.5]:
        i = np.argmin(abs(w - wi))
        print('                %6.2f | %.4f | %.4f | %.2f | %+.2f' % (w[i], abs(d['a_rt'][i]), abs(d['a_chi'][i]),
              abs(d['a_rt'][i] / a_hp[i]), np.angle(d['a_rt'][i] / d['a_chi'][i])))
    cent = lambda y: (taus[:, None] * y[:, s]**2).sum() / (y[:, s]**2).sum()
    width = lambda y: np.sqrt((taus[:, None]**2 * y[:, s]**2).sum() / (y[:, s]**2).sum() - cent(y)**2)
    print('envelope of the fringes vs the delay (11-17 eV): centroid / rms width of the AC power; RT high-pass %+.2f / '
          '%.2f fs' % (cent(d['hp_rt']), width(d['hp_rt'])))
    for m, y in d['ac'].items():
        y = highpass(y, taus)
        print('  chi %-11s %+.2f / %.2f fs | RT vs chi (same filter), rel. rms / ratio of the norms: ' % (m, cent(y),
              width(y)) + ' | '.join('%s %.2f / %.2f' % (k, rel(d['hp_rt'], y, mm), np.linalg.norm(d['hp_rt'][mm][:, s])
              / np.linalg.norm(y[mm][:, s])) for k, mm in wins.items() if k != 'all'))
    _hsex_ac.update(d)
    return _hsex_ac


_ip_maps = {}


def ip_maps_data(out):
    """
    Data of the figure maps_ip (IP, pump 6e9 kW/cm^2), counterpart of maps_hsex: Im Delta eps of the IP RT runs of
    D. Sangalli (bands 1-15, pump along +x only) and of the IP chi of the kx16 grid (bands 3-6, total broadening 0.6 eV,
    cubic terms only, accumulated envelope, pump of the RT runs, INVINT correction) at the same delays, w.r.t. the
    earliest delay (-10.66 fs), on a 0.02 eV grid in the output range of the chi (13.1-21.8 eV).
    """
    if _ip_maps:
        return _ip_maps
    E, eps, taus_all = load_davide('td-ip-ber')
    r = chi_kgrids(out)
    tr = O.Transient_Response(r['freqs'], r['kx16_chi1'], {key: r['kx16_%d_%d' % key] for key in MIX_KEYS},
                              r['kx16_EP'], WP_NL, centrosymmetric=True, verbose=False)
    pump = load_nl(rt_id('3-6', 6e9))                                   # pump of the RT runs (our pump-only run)
    E0P, sigma, wP = pump.Efield2[0]['amplitude'], pump_center(pump)[1], pump.Efield2[0]['freq_range'][0] * Const.HaToeV
    w, dchi = tr.dchi(taus_all, E0P, pump='accumulated', sigma=sigma, wP=wP)
    Em = np.arange(w[0], w[-1] + 1e-9, 0.02)
    full = CubicSpline(w, (4 * np.pi * invint_correction(w, dchi)).imag, axis=1)(Em)
    d = dict(Em=Em, taus=taus_all[1:], dim_chi=full[1:] - full[0],
             dim_rt=np.array([np.interp(Em, E, y - eps[0].imag) for y in eps[1:].imag]))
    taus = d['taus']
    print('maps_ip: %d delays %.2f..%.2f fs (reference %.2f fs), E0P %.4e au, sigma %.3f fs, wP %.3f eV' % (
          len(taus), taus[0], taus[-1], taus_all[0], E0P, sigma, wP))
    wins = {'all': np.ones(len(taus), bool), 'tau < -1.5': taus < -1.5, '|tau| < 1.5': np.abs(taus) < 1.5,
            'tau > 1.5': taus > 1.5}
    for lo, hi in [(Em[0], Em[-1]), (13.6, 17.5)]:
        s = (Em >= lo - 1e-9) & (Em <= hi + 1e-9)
        rt, chi = d['dim_rt'][:, s], d['dim_chi'][:, s]
        print('maps_ip, Delta Im eps in %.1f-%.1f eV, RT vs chi: rel. rms / ratio of the maxima RT/chi: ' % (lo, hi) +
              ' | '.join('%s %.2f / %.2f' % (k, np.linalg.norm(rt[m] - chi[m]) / np.linalg.norm(chi[m]),
                                            np.abs(rt[m]).max() / np.abs(chi[m]).max()) for k, m in wins.items()))
    print('maps_ip: best rigid shift of the chi spectrum w.r.t. the RT one in 13.6-17.5 eV (eV): ' + ', '.join(
          '%+.2f fs %+.2f' % (taus[i], compare(Em, d['dim_chi'][i].astype(complex), d['dim_rt'][i].astype(complex),
                                              (13.6, 17.5))[2]) for i in [np.argmin(np.abs(taus - t)) for t in
                                                                           (-2.9, -1.4, 0.1, 1.6, 3.1)]))
    _ip_maps.update(d)
    return _ip_maps


T_PROBES_DENSE = np.round(np.arange(11.0, 21.0 + 1e-6, 0.25), 2)    # probe times of the dense delay grid (fs)
HSEX_WINDOW = (8.7, 17.)      # energy window of the HSEX results of the article (eV; 11-17 eV before 2026-12-14)
HSEX_WINDOWS = [(11., 17.), HSEX_WINDOW, (8.7, 11.)]    # windows of the printed measures
_hsex_dense = {}


def demod_2wp(y, taus, sigma, wP):
    # complex amplitude a(w) of the 2wP component of y (delays, energies): least squares fit of f^2 Re[a e^{2i wP tau}],
    # f^2 = exp(-tau^2/sigma^2), on all the delays (as `demod` of hsex_ac_data and of Dchi-neq_Analysis.ipynb)
    g = np.exp(-taus**2 / sigma**2)
    return 2 * (y * (g * np.exp(-2j * wP / HB * taus))[:, None]).sum(0) / (g**2).sum()


def hsex_dense_data():
    """
    Data of the figures of the article on the dense delay grid (HSEX, kx16, bands 3-6, pump 6e7 kW/cm^2 along +x and -x,
    41 probe times 11-21 fs, tau = -4.91..+5.09 fs; section "Maps vs the delay: RT third order ..." of
    Dchi-neq_Analysis.ipynb): even part of the RT Delta eps and 4 pi dchi from the HSEX chi (CRANKNIC correction, pump of
    the RT runs) with the two envelope models, on the output grid w of the chi; Im Delta eps on a 0.02 eV grid in
    HSEX_WINDOW for the maps (chi by cubic spline). Computed once. The printed measures are those of the article: relative
    difference ||chi - RT|| / ||RT|| and ratio of the maxima chi/RT in each window of HSEX_WINDOWS (the notebook divides
    by the chi and gives RT/chi; 11-17 eV is the window of the article before 2026-12-14).
    """
    if _hsex_dense:
        return _hsex_dense
    E, eps_eq, even, taus, t_P, sigma, E0P, wP = rt_even(6e7, 'hsex', T_PROBES_DENSE)
    taus = np.array(taus)
    tr = chi_hsex()
    w = tr.w
    models = ['accumulated', 'probe time']
    rt = np.array([np.interp(w, E, y.real) + 1j * np.interp(w, E, y.imag) for y in even])
    chi = {m: 4 * np.pi * cranknic_correction(w, tr.dchi(taus, E0P, pump=m, sigma=sigma, wP=wP)[1]) for m in models}
    tr_ac = O.Transient_Response(tr.freqs, tr.chi1, {(1, 0): tr.chi1, (1, 2): tr.keys[(1, 2)], (1, -2): tr.keys[(1, -2)]},
                                 tr.E0P, tr.wP, verbose=False)        # chi_0 = 0: only the chi_+- terms (AC part)
    ac = {m: (4 * np.pi * cranknic_correction(w, tr_ac.dchi(taus, E0P, pump=m, sigma=sigma, wP=wP)[1])).imag
          for m in models}
    zero = np.zeros_like(tr.chi1)
    tr_dc = O.Transient_Response(tr.freqs, tr.chi1, {(1, 0): tr.keys[(1, 0)], (1, 2): zero, (1, -2): zero}, tr.E0P,
                                 tr.wP, verbose=False)                # chi_0 term only (DC part)
    dc = {m: (4 * np.pi * cranknic_correction(w, tr_dc.dchi(taus, E0P, pump=m, sigma=sigma, wP=wP)[1])).imag
          for m in models}
    Em = np.round(np.arange(HSEX_WINDOW[0], HSEX_WINDOW[1] + 1e-9, 0.02), 6)
    d = dict(taus=taus, w=w, rt=rt, chi=chi, ac=ac, dc=dc, Em=Em, E=E, even=even, t_P=t_P, sigma=sigma, wP=wP, E0P=E0P,
             dim_rt=np.array([np.interp(Em, E, y.imag) for y in even]),
             dim_chi={m: CubicSpline(w, chi[m].imag, axis=1)(Em) for m in models},
             dim_dc=CubicSpline(w, dc['accumulated'], axis=1)(Em), dim_ac=CubicSpline(w, ac['accumulated'], axis=1)(Em))

    # printed numbers, on the output grid w, in each window of HSEX_WINDOWS
    print('hsex_dense: %d delays %.2f..%.2f fs, E0P %.4e au, sigma %.3f fs, wP %.3f eV, output grid %.3f-%.3f eV'
          % (len(taus), taus[0], taus[-1], E0P, sigma, wP, w[0], w[-1]))
    for lo, hi in HSEX_WINDOWS:
        print('--- window %g-%g eV' % (lo, hi))
        s = (w >= lo - 1e-9) & (w <= hi + 1e-9)
        wins = {'all': np.ones(len(taus), bool), 'tau < -1.5': taus < -1.5, '|tau| < 1.5': np.abs(taus) < 1.5,
                'tau > 1.5': taus > 1.5}
        rel = lambda y, ref, m: np.linalg.norm((y - ref)[m][:, s]) / np.linalg.norm(ref[m][:, s])
        rmax = lambda y, ref, m: np.abs(y[m][:, s]).max() / np.abs(ref[m][:, s]).max()
        for lab, part in [('Delta eps (complex)', lambda x: x), ('Delta Im eps', np.imag)]:
            print('maps, %s, chi vs RT even part: rel. difference (/RT) / ratio of the maxima chi/RT' % lab)
            for m in models:
                print('  %-11s ' % m + ' | '.join('%s %.2f / %.2f' % (k, rel(part(chi[m]), part(rt), mm),
                                                                    rmax(part(chi[m]), part(rt), mm)) for k, mm in wins.items()))
        for m in models:
            per = [(rel(chi[m], rt, np.arange(len(taus)) == i), rmax(chi[m], rt, np.arange(len(taus)) == i))
                   for i in range(len(taus))]
            print('per delay (%s), rel. difference / ratio of the maxima: ' % m + ', '.join(
                  '%+.2f %.2f/%.2f' % (t, a, b) for t, (a, b) in zip(taus, per)))
        # oscillating (AC) part: high-pass in the delay of the RT even part vs the same filter on the chi AC part
        hp_rt = highpass(rt.imag, taus)
        hp_ac = {m: highpass(ac[m], taus) for m in models}
        a_rt, a_hp = demod_2wp(hp_rt, taus, sigma, wP), {m: demod_2wp(hp_ac[m], taus, sigma, wP) for m in models}
        a_ac = demod_2wp(ac['accumulated'], taus, sigma, wP)
        big = s & (np.abs(a_ac) > 0.5 * np.abs(a_ac[s]).max())
        cent = lambda y: (taus[:, None] * y[:, s]**2).sum() / (y[:, s]**2).sum()
        for m in models:
            print('AC part (%s): RT high-pass vs chi AC high-pass, rel. difference (/RT) / ratio of the norms chi/RT: '
                  % m + ' | '.join('%s %.2f / %.2f' % (k, rel(hp_ac[m], hp_rt, mm), np.linalg.norm(hp_ac[m][mm][:, s])
                                                      / np.linalg.norm(hp_rt[mm][:, s])) for k, mm in wins.items()))
        print('AC power vs the delay, centroid: RT %+.2f fs, ' % cent(hp_rt) + ', '.join('chi %s %+.2f fs' % (m, cent(hp_ac[m]))
                                                                                  for m in models))
        full = chi['accumulated'].imag[:, s]
        print('DC and AC parts of the chi map (accumulated, Delta Im eps): norm DC/full %.3f, AC/full %.3f, '
              'max|AC|/max|DC| %.3f' % (np.linalg.norm(dc['accumulated'][:, s]) / np.linalg.norm(full),
                                        np.linalg.norm(ac['accumulated'][:, s]) / np.linalg.norm(full),
                                        np.abs(ac['accumulated'][:, s]).max() / np.abs(dc['accumulated'][:, s]).max()))
        print('2wP component where |a_chi| > max/2 (%.2f-%.2f eV): |a| chi/RT (same filter) %.2f-%.2f (median %.2f), '
              'max |arg a RT - arg a chi| %.3f rad' % (w[big].min(), w[big].max(), np.abs(a_hp['accumulated'] / a_rt)[big].min(),
              np.abs(a_hp['accumulated'] / a_rt)[big].max(), np.median(np.abs(a_hp['accumulated'] / a_rt)[big]),
              np.abs(np.angle(a_rt / a_ac))[big].max()))
    _hsex_dense.update(d)
    return _hsex_dense


def fringes_data(big=0.5):
    """
    Oscillation at 2wP of the AC part (HSEX, pump 6e7 kW/cm^2 of the RT runs; Sec. IV B of the article): with the
    envelope at the probe time the AC part of Delta Im eps is f^2(tau) Re[a e^{2i wP tau}],
    a(w) = -i pi E0P^2 (chi_+^* - chi_-), with the CRANKNIC correction on chi_+-; contributions a_p (chi_+) and a_m
    (chi_-). Check: 2wP component fitted (demod_2wp) on the AC part of the chi on the dense delay grid with the two
    envelope models. The printed numbers are those of the text (energies where |a| > big * max|a|).
    """
    d = hsex_dense_data()
    tr = chi_hsex()
    w, comp = tr.w, tr.components()
    chi_p, chi_m = cranknic_correction(w, comp['chi_+']), cranknic_correction(w, comp['chi_-'])
    chi1 = cranknic_correction(w, np.interp(w, tr.freqs, tr.chi1.real) + 1j * np.interp(w, tr.freqs, tr.chi1.imag))
    Ex, E0P, wP, taus, sigma = w[np.argmax(chi1.imag)], d['E0P'], d['wP'], d['taus'], d['sigma']
    a_p = -1j * np.pi * E0P**2 * np.conj(chi_p)
    a_m = 1j * np.pi * E0P**2 * chi_m
    a = a_p + a_m
    a_fit = {m: demod_2wp(d['ac'][m], taus, sigma, wP) for m in ['probe time', 'accumulated']}

    # printed numbers
    s = np.abs(a) > big * np.abs(a).max()
    print('fringes: E0P %.4e au, wP (phases) %.3f eV, E_x %.3f eV, energies with |a| > %.1f max: %s' %
          (E0P, wP, Ex, big, ', '.join('%.2f-%.2f' % (w[i], w[j]) for i, j in _runs(s))))
    for m, af in a_fit.items():
        r = np.abs(af / a)
        print('  fit of the chi AC map (%s) vs the formula: |a| ratio %.3f-%.3f, max |phase difference| %.3f rad '
              '(whole output grid %.2f-%.2f eV: %.3f-%.3f, %.3f rad)' % (m, r[s].min(), r[s].max(),
              np.abs(np.angle(af / a))[s].max(), w[0], w[-1], r.min(), r.max(), np.abs(np.angle(af / a)).max()))
    loc = lambda y, sign: [i for i in range(1, len(y) - 1) if sign * (y[i] - y[i - 1]) > 0 and sign * (y[i + 1] - y[i]) < 0]
    A = np.abs(a)
    print('  |a| (1e-3): maxima %s; minima %s' % (', '.join('%.2f eV %.3f' % (w[i], 1e3 * A[i]) for i in loc(A, 1)),
                                                 ', '.join('%.2f eV %.3f' % (w[i], 1e3 * A[i]) for i in loc(A, -1))))
    print('  E_x + wP = %.2f eV, E_x + 2wP = %.2f eV, E_x - 2wP = %.2f eV (wP of the chi runs %.3f eV)'
          % (Ex + tr.wP, Ex + 2 * tr.wP, Ex - 2 * tr.wP, tr.wP))
    iE = np.argmin(np.abs(w - Ex))
    print('  at E_x: |a_m|/|a_p| = %.2f; crossing |a_p| = |a_m| at %s eV' % (
        np.abs(a_m[iE]) / np.abs(a_p[iE]),
        ', '.join('%.2f' % (w[i] + (w[i + 1] - w[i]) * x) for i, x in _crossings(np.abs(a_p) - np.abs(a_m)))))
    slope = -np.gradient(np.unwrap(np.angle(a)), w) / (2 * wP / HB)       # d tau_k / d w (fs/eV)
    for lab, m in [('chi_- dominates (|a_m| > 2|a_p|)', np.abs(a_m) > 2 * np.abs(a_p)),
                   ('chi_+ dominates (|a_p| > 2|a_m|)', np.abs(a_p) > 2 * np.abs(a_m))]:
        mm = m & s
        print('  tilt of the crests d tau_k/d w, %s and |a| > %.1f max: median %+.2f fs/eV (%+.2f..%+.2f), %.2f-%.2f eV'
              % (lab, big, np.median(slope[mm]), slope[mm].min(), slope[mm].max(), w[mm].min(), w[mm].max()))
    return dict(w=w, a=a, a_p=a_p, a_m=a_m, a_fit_accumulated=a_fit['accumulated'], a_fit_probe_time=a_fit['probe time'],
                Ex=Ex, wP=tr.wP, wP_phase=wP, E0P=E0P)


def _runs(mask):
    # (first, last) indices of the runs of True in a boolean array
    idx = np.flatnonzero(np.diff(np.concatenate([[0], mask.astype(int), [0]])))
    return list(zip(idx[::2], idx[1::2] - 1))


def _crossings(y):
    # (i, x): zeros of y by linear interpolation between i and i + 1
    return [(i, y[i] / (y[i] - y[i + 1])) for i in range(len(y) - 1) if y[i] * y[i + 1] < 0]


def plot_maps(out, d, name, tau_cut=0.):
    # maps of Delta Im eps vs the delay and the probe energy, RT (d['dim_rt']) and chi (d['dim_chi']) with the same color
    # scale, and the spectra at the delay nearest to tau_cut (figures maps_hsex and maps_ip)
    i = np.argmin(np.abs(d['taus'] - tau_cut))
    v = max(np.abs(d['dim_rt']).max(), np.abs(d['dim_chi']).max())
    fig = plt.figure(figsize=(7, 2.9))
    gs = fig.add_gridspec(1, 5, width_ratios=[2, 2, 0.1, 0.45, 1.2], wspace=0.08)
    axes = [fig.add_subplot(gs[0])]
    axes += [fig.add_subplot(gs[k], sharey=axes[0]) for k in [1, 4]]
    for ax, y, t in zip(axes[:2], [d['dim_rt'], d['dim_chi']], ['RT', r'from the $\chi$']):
        pc = ax.pcolormesh(d['taus'], d['Em'], y.T, cmap='bwr', norm=TwoSlopeNorm(0, -v, v), shading='gouraud',
                           rasterized=True)
        ax.axvline(d['taus'][i], color='k', lw=0.8, ls='--')
        ax.set_xlabel(r'delay $\tau$ (fs)')
        ax.set_title(t, fontsize=9)
    fig.colorbar(pc, cax=fig.add_subplot(gs[2])).ax.set_title(r'$\Delta$Im $\varepsilon$', fontsize=8)
    axes[0].set_ylabel('probe energy (eV)')
    axes[2].plot(d['dim_rt'][i], d['Em'], 'k', lw=1.2, label='RT')
    axes[2].plot(d['dim_chi'][i], d['Em'], 'b--', lw=1, label=r'$\chi$')
    axes[2].axvline(0, color='gray', lw=0.5)
    axes[2].set_xlabel(r'$\Delta$Im $\varepsilon$, $\tau$ = %+.2f fs' % d['taus'][i])
    axes[2].legend(frameon=False)
    for ax in axes[1:]:
        ax.tick_params(labelleft=False)
    fig.savefig(os.path.join(out, name + '.jpeg'))
    plt.close(fig)


def fig_maps_hsex(out, tau_cut=0.):
    """
    Delta Im eps vs the delay and the probe energy (HSEX, pump 6e9 kW/cm^2): RT runs of D. Sangalli (bands 3-12) and the
    chi (bands 3-6, accumulated envelope), same color scale, and the spectra at the delay nearest to tau_cut.
    """
    plot_maps(out, hsex_ac_data(), 'maps_hsex', tau_cut)


def fig_maps_ip(out, tau_cut=0.):
    """
    Counterpart of maps_hsex at the IP level (pump 6e9 kW/cm^2): RT runs of D. Sangalli (bands 1-15) and the IP chi
    (kx16, bands 3-6, cubic terms, accumulated envelope, INVINT correction) in 13.1-21.8 eV.
    """
    plot_maps(out, ip_maps_data(out), 'maps_ip', tau_cut)


def fig_dc_hsex(out):
    """
    Origin of the horizontal bands of the maps (HSEX, pump 6e9 kW/cm^2): map of the DC part of the chi (chi_0 term only,
    accumulated envelope), same color scale as maps_hsex, and the spectra averaged over the delays: RT of D. Sangalli,
    full chi, DC part (chi_0) and AC part (chi_+- terms). Prints the numbers of the decomposition of chi_0 on the line
    shape of chi1: chi_0 ~ A chi1 + B dchi1/dw, B = -dE + i dGamma (shift and broadening per E0P^2/4).
    """
    d = hsex_ac_data()
    tr = chi_hsex(low=False)
    w, taus = d['w'], d['taus']
    pump = load_nl(rt_id('3-6', 6e9, level='hsex'))
    E0P = pump.Efield2[0]['amplitude']
    zero = np.zeros_like(tr.chi1)
    tr_dc = O.Transient_Response(tr.freqs, tr.chi1, {(1, 0): tr.keys[(1, 0)], (1, 2): zero, (1, -2): zero}, tr.E0P, tr.wP,
                                 verbose=False)
    E, eps, taus_all = load_davide()

    def im_map(t):
        _, dd = t.dchi(taus_all, E0P, pump='accumulated', sigma=d['sigma'], wP=d['wP'])
        y = (4 * np.pi * cranknic_correction(w, dd)).imag
        return y[1:] - y[0]
    full, dc = im_map(tr), im_map(tr_dc)
    ac = full - dc
    rt = np.array([np.interp(w, E, y - eps[0].imag) for y in eps[1:].imag])
    s = (w >= 11) & (w <= 17)
    avg = {k: v.mean(0) for k, v in [('rt', rt), ('full', full), ('dc', dc), ('ac', ac)]}
    print('dc_hsex: norm of the maps (11-17 eV) DC/full %.2f, AC/full %.2f; average over the %d delays: max |<AC>| / '
          'max |<DC>| %.1e; RT average vs DC average: rel. rms %.2f, ratio of the maxima %.2f' % (
          np.linalg.norm(dc[:, s]) / np.linalg.norm(full[:, s]), np.linalg.norm(ac[:, s]) / np.linalg.norm(full[:, s]),
          len(taus), np.abs(avg['ac'][s]).max() / np.abs(avg['dc'][s]).max(),
          np.linalg.norm((avg['rt'] - avg['dc'])[s]) / np.linalg.norm(avg['dc'][s]),
          np.abs(avg['rt'][s]).max() / np.abs(avg['dc'][s]).max()))
    # line shape of chi_0 around the exciton
    chi1 = cranknic_correction(w, np.interp(w, tr.freqs, tr.chi1.real) + 1j * np.interp(w, tr.freqs, tr.chi1.imag))
    chi0 = cranknic_correction(w, tr.components()['chi_0'])
    d1 = np.gradient(chi1, w)
    y0 = chi0.imag
    k = np.where((np.sign(y0[:-1]) != np.sign(y0[1:])) & (w[:-1] > 12) & (w[:-1] < 14))[0]
    print('dc_hsex: exciton %.2f eV; Im chi_0 changes sign at %s eV' % (w[np.argmax(chi1.imag)], ', '.join(
          '%.2f' % (w[j] - y0[j] * (w[j + 1] - w[j]) / (y0[j + 1] - y0[j])) for j in k)))
    for e in [12.2, 12.8, 13.4]:
        i = np.argmin(abs(w - e))
        print('  %.2f eV: Im chi_0 %+.3e au, <Delta Im eps>: DC %+.4f, RT %+.4f' % (w[i], y0[i], avg['dc'][i], avg['rt'][i]))
    m = (w >= 12.4) & (w <= 13.5)
    rel = lambda f: np.linalg.norm((chi0 - f)[m]) / np.linalg.norm(chi0[m])
    (A, B), *_ = np.linalg.lstsq(np.array([chi1[m], d1[m]]).T, chi0[m], rcond=None)
    b = np.vdot(d1[m], chi0[m]) / np.vdot(d1[m], d1[m])
    v = np.r_[d1[m].real, d1[m].imag]
    br = np.dot(v, np.r_[chi0[m].real, chi0[m].imag]) / np.dot(v, v)
    a = np.vdot(chi1[m], chi0[m]) / np.vdot(chi1[m], chi1[m])
    print('dc_hsex: chi_0 in 12.4-13.5 eV, rel. residual of the fit: A chi1 + B dchi1/dw %.2f, B dchi1/dw %.2f, real B '
          '(shift only) %.2f, A chi1 (strength only) %.2f' % (rel(A * chi1 + B * d1), rel(b * d1), rel(br * d1), rel(a * chi1)))
    for I in [6e7, 6e9]:
        e2 = (tr.E0P**2 / 4) * I / 1e6
        print('  pump %.0e kW/cm^2: shift dE = -Re B E0P^2/4 = %+.4f eV, broadening dGamma = Im B E0P^2/4 = %+.4f eV, '
              'A E0P^2/4 = %+.4f %+.4fi' % (I, -B.real * e2, B.imag * e2, (A * e2).real, (A * e2).imag))

    Em = d['Em']
    dcm = CubicSpline(w, dc, axis=1)(Em)
    vmax = max(np.abs(d['dim_rt']).max(), np.abs(d['dim_chi']).max())
    fig = plt.figure(figsize=(7, 2.9))
    gs = fig.add_gridspec(1, 4, width_ratios=[2, 0.1, 0.45, 1.6], wspace=0.08)
    ax = fig.add_subplot(gs[0])
    pc = ax.pcolormesh(taus, Em, dcm.T, cmap='bwr', norm=TwoSlopeNorm(0, -vmax, vmax), shading='gouraud',
                       rasterized=True)
    ax.set_xlabel(r'delay $\tau$ (fs)')
    ax.set_ylabel('probe energy (eV)')
    ax.set_title(r'from the $\chi$, $\chi^{(3)}_0$ term only', fontsize=9)
    fig.colorbar(pc, cax=fig.add_subplot(gs[1])).ax.set_title(r'$\Delta$Im $\varepsilon$', fontsize=8)
    ax2 = fig.add_subplot(gs[3], sharey=ax)
    ax2.plot(avg['rt'], w, 'k', lw=1.2, label='RT')
    ax2.plot(avg['full'], w, 'b--', lw=1, label=r'$\chi$')
    ax2.plot(avg['dc'], w, 'c:', lw=1.4, label=r'$\chi$, $\chi^{(3)}_0$ only')
    ax2.plot(avg['ac'], w, 'm-', lw=0.8, label=r'$\chi$, $\chi^{(3)}_\pm$ only')
    ax2.axvline(0, color='gray', lw=0.5)
    ax2.set_xlabel(r'$\Delta$Im $\varepsilon$, average over $\tau$')
    ax2.tick_params(labelleft=False)
    ax2.set_ylim(Em[0], Em[-1])
    ax2.legend(frameon=False, fontsize=7, loc='center right', bbox_to_anchor=(1.03, 0.62), handlelength=1.2)
    fig.savefig(os.path.join(out, 'dc_hsex.jpeg'))
    plt.close(fig)


def line_fit_data(win_eq=(12.0, 13.8), win_neq=(12.2, 13.8), pump_int=6e9):
    """
    Line shape of the exciton (HSEX): fit of chi1 (CRANKNIC correction) with a line S/(E_x - i Gamma - w) plus a linear
    complex background in win_eq, and fit of the DC change for a monochromatic pump of intensity pump_int, |E_P|^2 chi_0,
    with (dS/S) chi1 + (-dE + i dGamma) dchi1/dw on the fitted line in win_neq (three real parameters). Returns the
    output grid w, chi1, the equilibrium fit, |E_P|^2 chi_0, its fit and its three terms, and the parameters.
    """
    from scipy.optimize import least_squares
    tr = chi_hsex()
    w = tr.w
    chi1 = cranknic_correction(w, np.interp(w, tr.freqs, tr.chi1.real) + 1j * np.interp(w, tr.freqs, tr.chi1.imag))
    EP2 = (tr.E0P**2 / 4) * pump_int / 1e6                      # |E_P|^2 at pump_int (E0P of the chi runs at 1e6)
    dchi = EP2 * cranknic_correction(w, tr.components()['chi_0'])

    line = lambda p, x: p[0] / (p[1] - 1j * p[2] - x)
    s = (w >= win_eq[0]) & (w <= win_eq[1])

    def res(p):
        r = line(p, w[s]) + (p[3] + 1j * p[4]) + (p[5] + 1j * p[6]) * (w[s] - 13)
        return np.r_[(r - chi1[s]).real, (r - chi1[s]).imag]
    i0 = np.argmax(chi1.imag)
    p = least_squares(res, [chi1.imag[i0] * 0.4, w[i0], 0.4, 0, 0, 0, 0]).x
    S, Ex, G = p[:3]
    model = line(p, w)
    fit_eq = model + (p[3] + 1j * p[4]) + (p[5] + 1j * p[6]) * (w - 13)
    print('line_fit_hsex: equilibrium fit in %.1f-%.1f eV: S %.4f eV, E_x %.3f eV, Gamma %.3f eV (FWHM %.3f eV), '
          'background %+.3f%+.3fi + (%+.3f%+.3fi)(w-13); rel. residual %.3f' % (win_eq + (S, Ex, G, 2 * G) + tuple(p[3:])
          + (np.linalg.norm((fit_eq - chi1)[s]) / np.linalg.norm(chi1[s]),)))
    d1 = S / (Ex - 1j * G - w)**2                               # d(line)/dw
    terms = {'strength': model, 'shift': -d1, 'broadening': 1j * d1}
    m = (w >= win_neq[0]) & (w <= win_neq[1])
    M = np.array([np.r_[t[m].real, t[m].imag] for t in terms.values()]).T
    c = np.linalg.lstsq(M, np.r_[dchi[m].real, dchi[m].imag], rcond=None)[0]
    fit = sum(ci * t for ci, t in zip(c, terms.values()))
    print('line_fit_hsex: DC change at %.0e kW/cm^2 in %.1f-%.1f eV: dS/S %+.4f, dE %+.4f eV, dGamma %+.4f eV; rel. '
          'residual %.2f (at 6e7 kW/cm^2: dS/S %+.5f, dE %+.4f eV, dGamma %+.4f eV)' % ((pump_int,) + win_neq + tuple(c) + (
          np.linalg.norm((fit - dchi)[m]) / np.linalg.norm(dchi[m]),) + tuple(c * 6e7 / pump_int)))
    return dict(w=w, chi1=chi1, fit_eq=fit_eq, dchi=dchi, fit=fit, terms={k: ci * t for ci, (k, t) in
                zip(c, terms.items())}, S=S, Ex=Ex, Gamma=G, dS=c[0], dE=c[1], dGamma=c[2])


def fig_line_fit_hsex(out, win_eq=(12.0, 13.8), win_neq=(12.2, 13.8), pump_int=6e9, erange=(11.5, 14.5)):
    """
    Line shape of the exciton (HSEX). Left: Im eps = 4 pi Im chi1 (CRANKNIC correction) and the fit of a line
    S/(E_x - i Gamma - w) plus a linear complex background in win_eq. Right: the DC part of the transient response for a
    monochromatic pump of intensity pump_int, Delta Im eps = 4 pi Im (|E_P|^2 chi_0), and its fit with Eq. line_shape on
    the fitted line, (dS/S) chi1 + (-dE + i dGamma) dchi1/dw (three real parameters).
    """
    r = line_fit_data(win_eq, win_neq, pump_int)
    w, chi1, fit_eq, dchi, fit, Ex = r['w'], r['chi1'], r['fit_eq'], r['dchi'], r['fit'], r['Ex']
    e = (w >= erange[0]) & (w <= erange[1])
    fig, axes = plt.subplots(1, 2, figsize=(7, 2.8))
    ax = axes[0]
    ax.plot(w[e], 4 * np.pi * chi1.imag[e], 'k', lw=1.2, label=r'$\chi$ runs')
    ax.plot(w[e], 4 * np.pi * fit_eq.imag[e], 'r--', lw=1, label='fit, line + background')
    ax.axvline(Ex, color='gray', lw=0.6, ls='--')
    ax.set_ylabel(r'Im $\varepsilon$')
    ax.set_title('equilibrium', fontsize=9)
    ax.legend(frameon=False, fontsize=7)
    ax = axes[1]
    ax.plot(w[e], 4 * np.pi * dchi.imag[e], 'k', lw=1.2, label=r'$4\pi|E_\mathrm{P}|^2\chi^{(3)}_0$')
    ax.plot(w[e], 4 * np.pi * fit.imag[e], 'r--', lw=1, label='fit')
    ax.axhline(0, color='gray', lw=0.5)
    ax.axvline(Ex, color='gray', lw=0.6, ls='--')
    ax.set_ylabel(r'$\Delta$Im $\varepsilon$')
    ax.set_title(r'change by the pump (DC part, $6\cdot10^9$ kW/cm$^2$)', fontsize=9)
    ax.legend(frameon=False, fontsize=7)
    for ax in axes:
        ax.set_xlabel('energy (eV)')
        ax.set_xlim(*erange)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'line_fit_hsex.jpeg'))
    plt.close(fig)


def fig_ac_hsex(out):
    """
    Oscillations at 2wP (HSEX, pump 6e9 kW/cm^2): RT of D. Sangalli after the high-pass in the delay and AC part of the
    chi (chi_+- terms, accumulated envelope), same color scale; amplitude |a| and phase arg a of the 2wP component.
    """
    d = hsex_ac_data()
    w, ac = d['w'], d['ac']['accumulated']
    v = np.abs(ac).max()
    fig = plt.figure(figsize=(7, 3.0))
    gs = fig.add_gridspec(1, 6, width_ratios=[1, 1, 0.07, 0.3, 0.8, 0.8], wspace=0.1)
    axes = [fig.add_subplot(gs[0])]
    axes += [fig.add_subplot(gs[k], sharey=axes[0]) for k in [1, 4, 5]]
    for ax, y, t in zip(axes[:2], [d['hp_rt'], ac], ['RT, high-pass', r'$\chi$, AC part']):
        pc = ax.pcolormesh(d['taus'], w, y.T, cmap='bwr', norm=TwoSlopeNorm(0, -v, v), shading='gouraud',
                           rasterized=True)
        ax.set_xlim(-6, 6)
        ax.set_xlabel(r'delay $\tau$ (fs)')
        ax.set_title(t, fontsize=9)
    fig.colorbar(pc, cax=fig.add_subplot(gs[2])).ax.set_title(r'$\Delta$Im $\varepsilon$', fontsize=8)
    axes[0].set_ylabel('probe energy (eV)')
    axes[0].set_ylim(w[0], w[-1])
    axes[2].plot(np.abs(d['a_rt']), w, 'k', lw=1.2, label='RT')
    axes[2].plot(np.abs(d['a_chi']), w, 'b--', lw=1, label=r'$\chi$')
    axes[2].set_xlabel(r'amplitude $|a|$')
    axes[2].legend(frameon=False)
    axes[3].plot(np.unwrap(np.angle(d['a_rt'])), w, 'k', lw=1.2)
    axes[3].plot(np.unwrap(np.angle(d['a_chi'])), w, 'b--', lw=1)
    axes[3].set_xlabel(r'phase arg $a$ (rad)')
    for ax in axes[1:]:
        ax.tick_params(labelleft=False)
    fig.savefig(os.path.join(out, 'ac_hsex.jpeg'))
    plt.close(fig)


def fig_ac_traces_hsex(out, energies=(12.3, 16.0)):
    """
    Oscillations at 2wP vs the delay at two probe energies (HSEX, pump 6e9 kW/cm^2): RT of D. Sangalli after the
    high-pass and AC part of the chi with the accumulated envelope and with the envelope at the probe time.
    """
    d = hsex_ac_data()
    fig, axes = plt.subplots(1, len(energies), figsize=(7, 2.5), sharey=False)
    for ax, wi in zip(axes, energies):
        i = np.argmin(np.abs(d['w'] - wi))
        ax.plot(d['taus_fine'], d['ac_fine']['accumulated'][:, i], 'b', lw=1, label=r'$\chi$, accumulated envelope')
        ax.plot(d['taus_fine'], d['ac_fine']['probe time'][:, i], 'r--', lw=0.8,
                label=r'$\chi$, envelope at the probe time')
        ax.plot(d['taus'], d['hp_rt'][:, i], 'ko', ms=2.5, label='RT, high-pass')
        ax.axhline(0, color='gray', lw=0.5)
        ax.axvline(0, color='gray', lw=0.5, ls=':')
        ax.set_xlim(-7.5, 7.5)
        ax.set_xlabel(r'delay $\tau$ (fs)')
        ax.set_title('%.2f eV' % d['w'][i], fontsize=9)
    axes[0].set_ylabel(r'$\Delta$Im $\varepsilon$, oscillating part')
    fig.tight_layout()
    fig.legend(*axes[0].get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(0.5, 0.02), ncol=3,
               frameon=False)
    fig.savefig(os.path.join(out, 'ac_traces_hsex.jpeg'))
    plt.close(fig)


FIGURES = {'rt_setup': fig_rt_setup, 'rt_even_odd': fig_rt_even_odd, 'chi_kgrid': fig_chi_kgrid,
           'chi_pump': fig_chi_pump, 'dchi_rt': fig_dchi_rt,
           'dchi_rt_6e9': lambda out: fig_dchi_rt(out, pump_int=6e9, name='dchi_rt_6e9'), 'eq_hsex': fig_eq_hsex,
           'dchi_rt_hsex': lambda out: fig_dchi_rt(out, erange=(11, 17), name='dchi_rt_hsex', level='hsex'),
           'dchi_rt_hsex_6e9': lambda out: fig_dchi_rt(out, pump_int=6e9, erange=(11, 17), name='dchi_rt_hsex_6e9',
                                                       level='hsex'),
           'maps_hsex': fig_maps_hsex, 'ac_hsex': fig_ac_hsex, 'ac_traces_hsex': fig_ac_traces_hsex,
           'maps_ip': fig_maps_ip, 'chi3_ip': fig_chi3, 'chi3_hsex': lambda out: fig_chi3(out, level='hsex'),
           'dc_hsex': fig_dc_hsex, 'line_fit_hsex': fig_line_fit_hsex}

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Figures of the technical notes on LiF')
    parser.add_argument('figures', nargs='*', help='names of the figures (default: all): %s' % ', '.join(FIGURES))
    parser.add_argument('--out', default=os.path.join(HERE, 'Figures'), help='output folder of the jpeg files')
    args = parser.parse_args()
    out = os.path.expanduser(args.out)
    os.makedirs(out, exist_ok=True)
    for name in args.figures or FIGURES:
        FIGURES[name](out)

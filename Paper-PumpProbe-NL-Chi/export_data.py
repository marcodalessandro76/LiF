"""
Export of the data of the figures of the article (Paper-PumpProbe-NL-Chi/main.tex): one npz file per figure in Data/,
computed from the runs in NL_Chi, which are on the cluster only.

The calculations are NOT duplicated here: they come from the figure script of the technical notes
(Notes/make_figures.py, loaded as the module `notes`), so that the article and the notes show the same numbers. A new
calculation goes in Notes/make_figures.py (as a data function) and is exported here. The figures are then made from
the npz files by make_figures.py, which needs only numpy and matplotlib and runs also on the laptop.

Usage, on ismhpc from ~/work/LiF/Paper-PumpProbe-NL-Chi (or from a copy of the two scripts with the same layout):

    LIF_NL_CHI=$HOME/work/LiF/NL_Chi ~/miniconda3/bin/python export_data.py [name ...] [--out DIR]

Without names all the data files are written. Write them outside the cluster copy of the repository (e.g.
--out ~/tmp_claude/paper_data) and copy them to Paper-PumpProbe-NL-Chi/Data on the laptop, where they are committed.
"""
import os
import argparse
import importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def load_notes():
    # the figure script of the notes as the module `notes` (not with `import make_figures`: the scripts have the same
    # name)
    spec = importlib.util.spec_from_file_location('notes', os.path.join(HERE, '..', 'Notes', 'make_figures.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


notes = load_notes()
MODELS = ['probe time', 'accumulated']


def export_rt_setup(t_probes=(11.0, 13.0, 16.0, 19.0, 21.0)):
    """
    Pump field of the RT simulations (HSEX, 6e7 kW/cm^2, along +x) normalized to E0P, its maximum t_P and width sigma
    (fs), and the probe times t_probes (the first and the last of the 41, and three in between).
    """
    FsToAu = notes.Const.FsToAu
    run = notes.load_nl(notes.rt_id('3-6', 6e7, level='hsex'))                # pump-only run
    t_P, sigma = notes.pump_center(run)
    t_p = [notes.load_nl(notes.rt_id('3-6', 6e7, tp, level='hsex')).Efield[0]['initial_time'] / FsToAu
           for tp in t_probes]
    return dict(t=np.array(run.IO_TIME_points) / FsToAu,
                field=np.array(run.E_ext[0])[0].real / run.Efield2[0]['amplitude'],
                t_P=t_P, sigma=sigma, t_probes=np.array(t_p))


def export_eq_hsex():
    """
    Equilibrium eps with HSEX: RT probe-only run (smoothing 0.6 eV), its IP counterpart, and 1 + 4 pi chi1 of the chi
    runs (damping 0.6 eV, CRANKNIC correction) on the probe grid of the chi runs.
    """
    tr = notes.chi_hsex()
    E, eq = notes.rt_eps(notes.load_nl(notes.rt_id('3-6', None, 10.0, level='hsex')))
    E_ip, eq_ip = notes.rt_eps(notes.load_nl(notes.rt_id('3-6', None, 10.0)))
    return dict(E=E, eps_rt=eq, E_ip=E_ip, eps_rt_ip=eq_ip, freqs=tr.freqs,
                eps_chi=1 + 4 * np.pi * notes.cranknic_correction(tr.freqs, tr.chi1))


def export_chi3_hsex():
    """
    chi_0, chi_+, chi_- with HSEX (CRANKNIC correction, au) on the output grid w of the transient response, chi1 on the
    same grid, the exciton E_x (maximum of Im chi1) and the pump frequency wP of the chi runs (eV).
    """
    tr = notes.chi_hsex()
    w, comp = tr.w, tr.components()
    chi1 = notes.cranknic_correction(w, np.interp(w, tr.freqs, tr.chi1.real) + 1j * np.interp(w, tr.freqs, tr.chi1.imag))
    return dict(w=w, chi_0=notes.cranknic_correction(w, comp['chi_0']), chi_p=notes.cranknic_correction(w, comp['chi_+']),
                chi_m=notes.cranknic_correction(w, comp['chi_-']), chi1=chi1, Ex=w[np.argmax(chi1.imag)], wP=tr.wP)


def export_dchi_cuts(t_probes=(13.0, 16.0, 19.0)):
    """
    Delta eps at three delays (HSEX, 6e7 kW/cm^2): RT even part on the energies E of the RT spectra, and 4 pi dchi from
    the chi on the output grid w with the envelope at the probe time and with the accumulated envelope.
    """
    E, eps_eq, even, taus, t_P, sigma, E0P, wP = notes.rt_even(6e7, 'hsex', list(t_probes))
    tr = notes.chi_hsex()
    d = dict(E=E, rt_even=np.array(even), taus=np.array(taus))
    for m in MODELS:
        w, dc = tr.dchi(taus, E0P, pump=m, sigma=sigma, wP=wP)
        d['chi_' + m.replace(' ', '_')] = 4 * np.pi * notes.cranknic_correction(w, dc)
    d['w'] = w
    return d


def export_maps():
    """
    Maps of Delta Im eps vs the delay and the probe energy (HSEX, 6e7 kW/cm^2, 41 delays, 0.02 eV grid Em in 11-17 eV):
    RT even part, chi with the two envelope models, DC (chi_0) and AC (chi_+-) parts of the chi with the accumulated
    envelope; complex Delta eps of the RT even part and of the chi on the output grid w.
    """
    d = notes.hsex_dense_data()
    return dict(taus=d['taus'], Em=d['Em'], rt=d['dim_rt'], chi_accumulated=d['dim_chi']['accumulated'],
                chi_probe_time=d['dim_chi']['probe time'], dc=d['dim_dc'], ac=d['dim_ac'], w=d['w'], rt_w=d['rt'],
                chi_accumulated_w=d['chi']['accumulated'], chi_probe_time_w=d['chi']['probe time'])


def export_line_fit(pump_int=6e7):
    """
    Line shape of the exciton: chi1 and its fit (line + linear background), the DC change |E_P|^2 chi_0 for a
    monochromatic pump of intensity pump_int, its fit with the change of the line and the three terms; parameters.
    """
    r = notes.line_fit_data(pump_int=pump_int)
    return dict(w=r['w'], chi1=r['chi1'], fit_eq=r['fit_eq'], dchi=r['dchi'], fit=r['fit'],
                strength=r['terms']['strength'], shift=r['terms']['shift'], broadening=r['terms']['broadening'],
                S=r['S'], Ex=r['Ex'], Gamma=r['Gamma'], dS=r['dS'], dE=r['dE'], dGamma=r['dGamma'], pump_int=pump_int)


def export_fringes():
    """
    Oscillation at 2wP of the AC part (HSEX, pump 6e7 kW/cm^2): complex amplitude a(w) = -i pi E0P^2 (chi_+^* - chi_-)
    on the output grid w, the contributions of chi_+ and chi_-, the 2wP components fitted on the AC map of the chi with
    the two envelope models, E_x, wP of the chi runs and of the phases (eV), E0P (au).
    """
    return notes.fringes_data()


def export_kgrid_hsex():
    """
    k convergence at the HSEX level (Appendix B), kx8, kx12, kx16: chi_(1,+-1) (au) and 1 + 4 pi chi1 (CRANKNIC
    correction) on the probe grid freqs, chi_0, chi_+, chi_- (CRANKNIC correction, au) on the output grid w, the
    medians of |chi_(1,+-1)| in 10-20 and 11-17 eV, dk = 1/n (see notes.hsex_kgrid_data).
    """
    return notes.hsex_kgrid_data()

EXPORTS = {'rt_setup': export_rt_setup, 'eq_hsex': export_eq_hsex, 'chi3_hsex': export_chi3_hsex,
           'dchi_cuts': export_dchi_cuts, 'maps': export_maps, 'line_fit': export_line_fit, 'fringes': export_fringes,
           'kgrid_hsex': export_kgrid_hsex}

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Data of the figures of the article on LiF')
    parser.add_argument('names', nargs='*', help='names of the data files (default: all): %s' % ', '.join(EXPORTS))
    parser.add_argument('--out', default=os.path.join(HERE, 'Data'), help='output folder of the npz files')
    args = parser.parse_args()
    out = os.path.expanduser(args.out)
    os.makedirs(out, exist_ok=True)
    for name in args.names or EXPORTS:
        path = os.path.join(out, name + '.npz')
        np.savez_compressed(path, **EXPORTS[name]())
        print('%s: %.0f kB' % (path, os.path.getsize(path) / 1e3))

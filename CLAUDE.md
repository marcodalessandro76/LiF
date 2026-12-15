# LiF pump-probe project — notes for Claude Code

The user (Marco D'Alessandro) writes in Italian: reply in Italian. Code, docstrings and commit messages stay in English.
This is a research project: the work is on notebooks and analysis, not on the development of MPPI. MPPI (the python
package used for the computations and the analysis) has its own repository and its own notes
(`D:\Projects\Research\MPPI\CLAUDE.md`): changes to MPPI classes go there, in a separate session.

## Scientific goal
Compute the transient (non-equilibrium) absorption of bulk LiF in a pump-probe setup from the equilibrium non-linear
susceptibilities computed with `yambo_nl`, and compare it with the direct real-time (RT) simulations of Davide Sangalli
(one RT run for each pump-probe delay). Pump: IR, 1.55 eV (~800 nm). Probe: XUV/broad (around the F 2p / Li 1s
transitions, the analysis window is ~10-20 eV in the yambo_nl runs).

Theory (the reference PDFs of the work go in `References/`, tracked in git):
- `References/Pp_and_non_linear_functions.pdf` (Attaccalite, Sangalli; draft): chi_eff = P(w)/E_p(w);
  chi^neq,(1)[E_P](w) = (P_Pp(w) - P_P(w))/E_p(w) (pump-probe minus pump-only polarization, divided by the probe), and
  its expansion in equilibrium susceptibilities, Eq. (11):
  chi^neq - chi^eq,(1) = [chi2(w+wP,-wP) E_p(w+wP)/E_p(w) + chi2(w-wP,wP) E_p(w-wP)/E_p(w)] E_P(wP)
                       + [chi3(w,wP,-wP) + chi3(w-2wP,wP,wP) E_p(w-2wP)/E_p(w) + chi3(w+2wP,-wP,-wP) E_p(w+2wP)/E_p(w)] E_P^2(wP) + O(E_P^3)
  For a delta probe the ratios E_p(w')/E_p(w) are 1 (Eq. 12); for a monochromatic probe only chi3(w;w,wP,-wP)
  survives (Eq. 13); for a broad pulsed probe the shape of the probe enters. The note itself says that the frequency
  arguments and the treatment of the +-wP combinations still have to be fixed (red N.B.), and it uses real cos
  amplitudes (E_w = E_-w), not the convention of MPPI.
- `NL_Chi/Attivita nuova.txt`: the original plan (starting SAVE of Sangalli, how the YamboPy
  `o-*.YamboPy-SF_probe_order_n_m` files store chi at n times the probe and m times the pump frequency).
- `References/Report_LiF_Davide.pdf`: Davide's report on the RT transient absorption of LiF.
- `References/RT_Analisi_LiF.txt` (old, Jan 2026): plan of the RT transient absorption runs (Sangalli's folders and
  yambo_nl executable, probe-only / pump-probe / pump-only runs, pulse parameters, delay at pump-probe overlap).

### Translation of Eq. (11) into MPPI quantities (MPPI >= 1.3)
`Xn_frequency_mixing(data, X_order=(1,2)).compute_Xn()[0][(n,m)]` at probe frequency w is the ratio between the
component of P at n*w + m*wP and the product of the field amplitudes E(+-w)^|n| E(+-wP)^|m| (signs of n and m), with
E(w) = (i E0/2) exp(i w t0), E(-w) = E(w)^* (Boyd, Nonlinear Optics, Sec. 1.3). It therefore INCLUDES Boyd's
degeneracy factor D: chi(1,+-1) = 2 chi2, chi(1,+-2) = 3 chi3, third order part of chi(1,0) = 6 chi3(w;w,wP,-wP)|E_P(wP)|^2.
In these quantities the pump induced change of the response at the frequency w is

  dchi(w) = sum_{m=+-1,+-2} chi_(1,m)(w - m wP) * E_p(w - m wP)/E_p(w) * E_P(sign(m) wP)^|m|  +  [chi_(1,0)(w) - chi1(w)]

i.e. the key (1,m) must be read at the probe frequency w - m wP (shifted grid), the pump enters with its complex
amplitude E_P(+wP) = (i E0P/2) exp(i wP t0P) and E_P(-wP) = E_P(wP)^* (the delay enters through t0P), and
chi_(1,0) - chi1 already contains |E_P|^2 (chi1 from a probe-only run). To be checked against `eval_dchi_neq`
(see the open points).

## Repository and data
- Laptop: `D:\RICERCA\DFT AND MANY BODY\SIMULATIONS\LiF` (path with spaces: quote it). Cluster: `~/work/LiF` on ismhpc.
  Same git repo (GitHub `marcodalessandro76/LiF`, branch `main`), synced only through git (commit/push on one
  machine, pull on the other). In git there are only README, this file, `Attivita nuova.txt`, the notebooks, `References/`, the
  technical notes `Notes/` (LaTeX sources and figures) and the article `Paper-PumpProbe-NL-Chi/` (same, see "Article" below):
  the data (~11 GB on the cluster) are NOT in git and live only on the cluster (the yambo runs) or on the laptop
  (Davide's reports and tarballs in `NL_Chi/Davide_Google_drive`, ~320 MB).
  Never `git add` data folders, `.ipynb_checkpoints` or tarballs (see `.gitignore`).
- `NL_Chi/` (current work):
  - `YamboNL_Analysis.ipynb`: the yambo_nl datasets (MPPI YamboInput/YamboCalculator/Dataset, slurm, all appended
    with `skip=True`), no analysis: inversion check of the k sampling (`YamboDftParser.expand_IBZ_kpoints`), kx8 delta,
    delta runs on kx12/kx16, damping 0.3 eV sine + P&p runs on kx8/kx12 (`study_eta`) and kx16, the 39-frequency test
    grid, kx12 pump tests (1.6e7 at 39 frequencies, 4e6 at 155), restart and chunk repair of the corrupted frequencies.
    The sections of the runs deleted on 2026-10-12 (damping 0.1 eV production, chi(1,+-1) diagnostics, kx8 intensity
    scan, kx12 4e6 at 39 frequencies) were removed (git history, e.g. 3fd6f06).
  - `NL-Chi_Analysis.ipynb` (simplified 2026-10-12): linear response from the delta runs (kx8/kx12/kx16, eta 0.3 and
    0.5 eV: kx8 not adequate), chi from the damping 0.3 eV sine and P&p runs on kx12/kx16 (linear check, non-linear
    keys and their k dependence with 0.5 eV, relative sizes, quadratic/cubic ratio R and I_eq), kx12 pump intensity
    test (1e6, 4e6, 1.6e7), conclusions. The old diagnostics of chi(1,+-1) (kx8, damping 0.1 eV: X_order (1,3), raw
    spectrum of P(t), intensity scaling, integrator, first k tests), the old k convergence and the broadening
    validation on the oscillator were removed (summarized in one markdown cell; full version in git commit 3fd6f06).
  - `Dchi-neq_Analysis.ipynb` (2026-10-12): RT IP runs of Davide (reading, spectra, maps), kx16 damping 0.3 eV chi with
    `compute_Xn(broadening=0.3)` (total 0.6 eV = RT smoothing), formula and function `dchi_neq` (third order terms only,
    replaces `eval_dchi_neq`, which read the (1,+-2) keys on the wrong shifted grid):
    dchi(w,tau) = |E_P(tau)|^2 [x3(w) - chi_(1,2)(w-2wP) e^{-2i wP tau} - chi_(1,-2)(w+2wP) e^{2i wP tau}],
    |E_P|^2 = E0P^2/4 exp(-tau^2/sigma^2) (delta probe, QSFIELD PHPI90 pump = -E0 f(t) sin(wP(t-t_P)): minus sign from
    (+-i)^2; quasi-monochromatic pump, envelope at the probe time), w in 13.10-21.82 eV (exact index shift 32 = 2wP/step)
    (INVINT phase and energy shift corrected since 2026-10-13, see below). First
    comparison: good below 17.5 eV (bleach 17 eV ~1.5x larger than RT), shapes differ above.
    2026-10-13: a rigid shift of ~0.3 eV to the right of the chi spectra improves the agreement (rms 0.93 -> 0.44 in
    13.6-17.5 eV); it is static (same at all delays) and already in the equilibrium spectrum (edge of Im eps 0.26 eV
    below the RT earliest delay). QSFIELD PHPI90 checked in the Lumen source (`RT_small_a.F`): E = -E0 f [sin(wP tau) +
    tau cos(wP tau)/(wP sigma^2)], so the formula (sine, minus sign) is right. Same scissor (Davide's folder
    `sh6.0+str0.05`). IP optics runs with `yambo -o c` (section "IP linear response with yambo optics" at the end of
    `YamboNL_Analysis.ipynb`, `study_ip_bands`, kx16, bands 3-6/3-15/1-15, damping 0.6 eV, run in
    `kx16_nb100_NoTr_E100/ip-optics-bands_*-damp_0.6`): optics 1-15 = RT earliest delay (edge 0.03 eV: yambo 5.3 and
    Lumen agree); bands 7-15 move the edge by 0.07 eV only (bands 1-2 nothing) but add absorption above 19 eV and +0.5 to
    Re eps. `invint_correction` = chi(w_eff) exp(-i w_eff dt/2) (energy map + phase of the field delay dt/2, the phase is
    the larger effect): yambo_nl chi1 = optics 3-6 (edge 0.01 eV, eps 2%; delta run 0.8%). The equilibrium shift is
    solved. dEps: rms 0.93 -> 0.68, residual best shift 0.34 -> 0.22 eV, now dependent on the pump envelope (0.15-0.27
    near the maximum, 0.04-0.14 in the tail) with RT/chi3 amplitude 0.6-0.85 at the maximum: likely beyond third order
    (pump induced edge shift comparable to the 0.6 eV broadening; RT pump 1500x our highest perturbative test).
    2026-10-14, our RT runs (`yambo_nl`, Davide's IP setup, section "RT pump-probe runs" of `YamboNL_Analysis.ipynb`,
    `kx16_nb100_NoTr_E100/rt-ip-*`, 26 runs: bands 3-6 with pump 6e9/6e8/6e7 at t_p 13-19 fs, bands 1-15 6e9 at 16 fs
    and 6e7 at 14.5-17.5 fs, pump-only and probe-only references; analysis in the last section of
    `Dchi-neq_Analysis.ipynb`): our 1-15 6e9 run = Davide's (3e-7); probe-only CRANKNIC = optics (0.8%). Bands 1-15 vs
    3-6: same dEps in 13.6-17.5 eV (rms 0.03-0.08), very different above 18 eV. Intensity: 6e9 is beyond third order
    (fifth order 25-45% of the third near the maximum), 6e7 has the spurious linear-in-E_P term (k discretization)
    comparable with the third order: the orders are separated at each frequency with the three intensities
    (a e + b e^2 + c e^4). The third order part b agrees with chi3 near the pump maximum (tau -1.41/0.09 fs: rms
    0.28/0.19, amplitude 1.04/1.16, shift <= 0.1 eV, also above 17.5 eV): the residual 0.2 eV shift is from the orders
    above the third. Away from the maximum chi3/b = 0.6 (tau -2.9) and 1.4-1.7 (+1.6, +3.1): limit of the formula with
    the envelope at the probe time (probe polarization lives ~1.1 fs, sigma 3.2 fs); next: a formula with the time
    dependence of the envelope, chi with more bands for 18-22 eV.
    Reversed pump (`study_rt_neg`, bands 3-6, 6e7 along -x, `pump_sign=-1` in `build_rt_input`/`rt_id`, ids `-EP_6e7-neg`):
    the even part [dEps(+E_P)+dEps(-E_P)]/2 is the clean third order RT (odd part = spurious second order, as large as
    the even one at 6e7). It equals the fit b for tau >= 0 (rms 0.01-0.06), and chi3 reproduces it with no shift
    (<= 0.06 eV near the maximum) over 13-22 eV: rms 0.17/0.23, amplitude 0.95/1.20 at tau -1.41/0.09 fs; chi3/RT 0.69
    at -2.9 fs and 1.44/1.70 at +1.6/+3.1 fs (envelope approximation of the formula).
    Envelope correction (2026-10-14, section "Time dependence of the pump envelope", `dchi_neq_t`): the formula above
    takes chi3 at Omega = 0 (envelope at the probe time); the pump acts during the life of the probe coherence (~1.1 fs).
    Model: transform of the constant-envelope dchi to s = t - t_p, times W(tau,s) = (1/s) int_0^s f^2(tau+s') ds'
    (accumulated envelope: adiabatic Stark/Franz-Keldysh shift accumulated on the coherence), back to w; same W applied
    to the (1,+-2) terms (an extension, not derived). chi3 vs RT third order (even 6e7) at all 5 delays: amplitude
    1.04-1.07 (was 0.69-1.70), rms 0.17-0.26; the local weight f^2(tau+s) overcorrects. Reversed pump at 6e9 (6 more
    runs `-EP_6e9-neg`): odd part 6-13% of the even one (spurious term small); the even part at 6e9 departs from the
    third order up to +1.6 fs (rms 0.61-0.25, amplitude 0.74-0.82, spectrum up to 0.13 eV higher), coincides at +3.1 fs:
    the RT of Davide is beyond the perturbative regime near/before the pump maximum.
    Both notebooks come from the split (2026-10-05) of the old `Transient_Abs_NL-Chi.ipynb` (in the git history).
  - cluster only, `kx8_nb100_NoTr_E100/`, `kx12_nb100_NoTr_E100/`, `kx16_nb100_NoTr_E100/`: copies of Sangalli's
    NoTr_E100 SAVEs (`/work/sangalli/simulations/LiF/yambo/e80_kx6_pbe_sr/kx{8,12,16}_nb100/NoTr_E100/SAVE`: same
    lattice, 100 bands, the same 8 symmetries without inversion and time reversal, 100/294/648 IBZ points), copied
    without the yambo 5.2 setup databases and with the setup redone (`yambo` without arguments) with Lumen 2.1.0.
    Runs kept after the cleanup of 2026-10-12 (~8.5 GB deleted on /work, not in the home quota): delta
    (`lresponse-bands_3-6-delta`, NLstep 0.01 fs) on the three grids; damping 0.3 eV sine and P&p 1e6
    (`...nlenrange_10.0-25.016-nlensteps_155-...-damp_0.3-sin-nltime_100`) on kx8 (1 node), kx12 (P&p = the 2-node
    run) and kx16 (repaired); kx12 P&p 4e6 (155 frequencies) and 1.6e7 (39 frequencies, with its `_corrupted` and
    `_restart_NL_CPU_4.8` fragments); one corrupted run, the kx12 1-node P&p `..._corrupted` (case B of
    `YamboNL_Corrupted_Frequencies.ipynb`); the `_corrupted*` fragments inside the kx16 runs (cases D-F); the job outputs
    of the deleted 2-node runs (`job_..._2nodes.out`, kx12 `job_pulse..._corrupted.out`: MXM segfaults). Deleted: the
    damping 0.1 eV production and 5-frequency diagnostic runs (kx8, kx12), the kx8 intensity scan, the kx12 4e6 run at
    39 frequencies, the 2-node kx8 runs and the kx12 2-node sine `_corrupted` (case A, results kept as text).
  - cluster only, `Davide_data/`: Davide's RT results at kx16 in `20250312_Report_simulations_data_kx16_ball/` (plus
    tarballs): one folder per probe time `delta<t_p>fs` with `o-abs_0-50eV_sm0.6eV.YPP-eps_along_E` (E, Im eps x/y/z,
    Re eps x/y/z; ypp, Lorentzian smoothing 0.6 eV). Two sets: `td-hsex-cv-ber_..._3-12b` (HARTREE+SEX, 61 delays,
    10-60 eV) and `td-ip-ber_..._1-15b` (IP, 62 delays, 0-50 eV); yambo 5.3, CRANKNIC 3 as, 40 fs, no dephasing; probe
    DELTA along x; pump QSFIELD PHPI90 5SIGMA 1.56 eV, 6e9 kW/cm^2, sigma 3.219 fs, switched on at 0.003 fs. Pump
    maximum at t_P = 0.003 + (pi/wP) nint(5 sigma wP/pi) = 15.909 fs (yambo `RT_small_a`), delay tau = t_p - t_P
    (-7.41..+7.34 fs, step 0.25 fs; probe times read from the headers). No probe-only run: the reference is the earliest
    delay (t_p = 5.25 fs, tau = -10.66 fs), as in Davide's plotting script (`20250312_Report_simulations_data_kx16.py`:
    t0 = 15.9 fs, reference = first delay, Fresnel R at 72 deg; his "Neq." curve and right panel are averages over
    |tau - 0.1| <= 2 fs, his left panel shows -X). `Dchi-neq_Analysis.ipynb` uses only the IP set (`load_rt_runs`,
    `rt_quantity`, `plot_rt_spectra`, `plot_rt_map`; the dR/R map at 72 deg s-pol reproduces his figure). N.B. the RT
    pump is at 1.56 eV, the yambo_nl pump at 1.55 eV.
- `RT_Transient_Absorption/` (earlier work, transient absorption from RT simulations): `Transient_Absorption.ipynb`
  (fit of the experimental IR pump, MPPI Gaussian pulses vs ypp_rt fields, yambo_nl RT pump-probe dynamics with a 1.56 eV pump of fwhm 7.58 fs and a
  35 eV probe of fwhm 0.42 fs, transient spectra and reflectivity, delays 7.0 and 9.12 fs) and `Sum_frequency.ipynb`.
  Cluster only: `NoTr_E100` (SAVE + collisions `coll-par-cv_1-15B_X59RL-50B_noSM_H339RL_kpar`, fixsym for the 100
  field), `Field_test`, `nl_input_template`, three `td-hsex-*` runs.
- The old version of MPPI's `Analysis_Optics.ipynb`, based on the LiF runs (now replaced in MPPI by an analytical model),
  is in the MPPI git history: `git -C <MPPI> show b785feb:sphinx_source/tutorials/Analysis_Optics.ipynb`. It can be
  moved here.

## Technical notes (`Notes/`, LaTeX, started 2026-10-14)
Technical notes on this activity: NOT the paper, but a complete and as concise as possible explanation of what is
done (theory, implementation, computations) and of the notation and conventions. Written in English, in LaTeX.
- Files: `Notes/main.tex` (main file: `\documentclass[10pt,a4paper]{paper}`, then `\input{header.tex}`),
  `Notes/header.tex` (packages and new commands: put there the macros of the recurring symbols, e.g. the MPPI keys
  chi_(n,m), Delta eps, E_P, the pump envelope f, so that the notation stays uniform), figures in `Notes/Figures/`
  as jpeg (`\includegraphics{Figures/<name>.jpeg}`). Style of the user's example notes: header with inputenc utf8,
  babel (english here), amsmath/amsfonts/amssymb, bm (`\bm{}` for vectors), geometry (margin 1in), booktabs,
  graphicx, subcaption, tikz, `\parindent` 4pt; `\section`/`\subsection`, numbered equations with `\label{eq:...}` and
  `\eqref`, figures `[h!]` with `\label{fig:...}` and `Fig.~\ref{...}`, subfigures side by side for panels.
- Workflow: the notes are written on the laptop (LaTeX is there, not on the cluster) with the Claude of VS Code and
  compiled locally (the PDF is not tracked, `*.pdf` is in `.gitignore`; the LaTeX auxiliary files too). The data and
  the notebook executions are only on the cluster: the figures are made there (Claude CLI session in tmux `lif`, from
  the notebooks/data with a script kept in `Notes/`), saved as jpeg in `Notes/Figures` and pushed; the laptop session
  asks for them through the user (or checks small things with ssh, see "Cluster ismhpc"). Sync only through git, with
  a file edited on one side at a time.
- User's guidelines (2026-10-15): notes for the user and the colleagues (technical, explicit derivations). Section 1
  is the theory (P vs chi, delta probe, chi^neq, dchi for monochromatic and pulsed pump, accumulated envelope), written
  without MPPI notation (chi_0 = 6 chi3(w;w,wP,-wP), chi_+- = 3 chi3(w;w-+2wP,+-wP,+-wP)): the MPPI keys and the
  implementation come in the later sections. Vectors in bold (`\bm`) with Cartesian indices until the fields are
  taken along x. Only a delta probe (no monochromatic probe). Display equations must fit the line (split with align,
  check the log for Overfull \hbox). Bibliography in `Notes/biblio.bib` (bibtex, unsrt); do NOT cite the
  Attaccalite-Sangalli draft (these notes replace it). Do not attribute the RT simulations to D. Sangalli (he is a
  co-author, user's request 2026-10-30): they are "RT simulations"; when two sets must be distinguished, use their
  parameters (bands 3-6 / 3-12, number of delays, Sec. where they are described), not "ours"/"his". After each change Claude builds `Notes/main.pdf` in place
  with latexmk (user's request, 2026-10-19) and checks the log (errors, Overfull \hbox, undefined references); if the
  PDF is locked by the viewer (Acrobat: "I can't write on file main.pdf"), ask the user to close it. After a failed
  run latexmk does not recompile unchanged sources and reports the old errors (the log is not rewritten): use
  `latexmk -g` (force) once the lock is gone.
- Sources: this file (conventions, results, numbers) and the markdown cells of the notebooks (tracked in git, they can
  be read on the laptop): `Dchi-neq_Analysis.ipynb` ("Formula used for dchi^neq", "Frequency grids", "Correction of
  the INVINT integrator", "Our RT runs with the bands 3-6", "Pump intensity: third order RT response", "High pump
  intensity: orders above the third", "Time dependence of the pump envelope"), `NL-Chi_Analysis.ipynb` (chi
  extraction, chi(1,+-1), k convergence, pump intensity test), `YamboNL_Analysis.ipynb` (inputs of all the runs),
  `YamboNL_Corrupted_Frequencies.ipynb`; `References/Pp_and_non_linear_functions.pdf` (Attaccalite-Sangalli, Eq. 11),
  `References/Report_LiF_Davide.pdf`; Boyd, Nonlinear Optics, ch. 1 (conventions of the fields and of chi).
- Outline agreed as a starting point (to be refined with the user):
  1. Introduction: transient absorption of LiF from the equilibrium non-linear chi (yambo_nl) vs direct RT pump-probe
     runs (D. Sangalli's and ours).
  2. Conventions: E(t) = sum_n E(w_n) e^{-i w_n t}, E(-w) = E(w)^*, sine field E0 sin(w(t-t0)) -> E(w) = (i E0/2)
     e^{i w t0}; MPPI keys chi_(n,m) with Boyd's degeneracy factors (chi_(1,+-1) = 2 chi2, chi_(1,+-2) = 3 chi3,
     third order part of chi_(1,0) = 6 chi3(w;w,wP,-wP)|E_P|^2); units (yambo kWLm2 = kW/cm^2, E0 = sqrt(4 pi I/c)
     au, 1e6 kW/cm^2 -> 1.194e-4 au); Delta eps = 4 pi dchi.
  3. Theory: chi^neq expansion (Eq. 11 of the reference), exact third order expression for a delta probe
     (dchi(w,t_p) = 3 int dOmega e^{-i Omega t_p} int dw1 chi3(w; w-Omega, w1, Omega-w1) E_P(w1) E_P(Omega-w1), three
     groups Omega ~ 0, +-2wP), monochromatic limit = the formula with the envelope at the probe time
     (dchi = |E_P(tau)|^2 [x3(w) - chi_(1,2)(w-2wP) e^{-2i wP tau} - chi_(1,-2)(w+2wP) e^{2i wP tau}], minus sign
     from the sine pump), accumulated envelope model (W(tau,s) = (1/s) int_0^s f^2(tau+s') ds', Stark shift
     accumulated on the probe coherence; extension to the (1,+-2) terms not derived).
  4. Computation of chi with yambo_nl: SAVE and setup (kx16, bands 3-6, no inversion/time reversal symmetries,
     Lumen 2.1.0), sine and pump&probe runs (155 frequencies 10-25 eV, step wP/16, damping 0.3 eV, NLtime 100 fs,
     NLstep 0.01 fs, pump 1e6), harmonic analysis (`Xn_frequency_mixing`, X_order (1,2)), a posteriori broadening
     0.3 eV, INVINT correction, shifted frequency grids (2wP = 32 steps).
  5. Numerical issues: spurious chi_(1,+-1) (k discretization of the Berry coupling, decreases with the k grid,
     dropped), k convergence of the cubic terms, pump intensity test (4e6 perturbative, 1.6e7 not), silently corrupted
     frequencies of yambo_nl (short: detection and repair).
  6. RT runs: setup (CRANKNIC 3 as, 40 fs, no damping; DELTA probe; QSFIELD PHPI90 5SIGMA pump 1.56 eV, sigma 3.219 fs,
     t_P = 15.909 fs; delays), Delta eps = eps[P_Pp - P_P] - eps_eq with the 0.6 eV Lorentzian smoothing of the FT
     (a window of the analysis, not a dephasing), check vs D. Sangalli and vs yambo optics, bands 3-6 vs 1-15, pump
     intensities 6e9/6e7, reversed pump and even/odd parts.
  7. Results: chi3 vs RT third order (accumulated envelope: amplitude 1.04-1.07, rms 0.17-0.26), 6e9 beyond the
     perturbative regime (orders above the third, odd part small).
  8. Open points (k convergence of the cubic terms, bands above 6 for 18-22 eV, residual 5% / 0.07 eV).
- State (2026-10-19): Sec. 1 (theory) of `Notes/main.tex` is done and agreed with the user; Sec. 2 (extraction of the
  chi from the RT polarization with sine fields: switch-on and damping, harmonic fit for one and two fields, mixing
  keys chi_(n,m), field amplitudes; a general description of the method of MPPI, no implementation details) is done.
  Sec. 3 "Transient absorption of LiF" (structure given by the user, 2026-10-19): 3.1 RT transient absorption (3.1.1
  setup of our RT runs at 6e7 kW/cm^2, kx16, bands 3-6, with the figure of the pump and of the probe times; 3.1.2 even
  and odd parts in the pump field with the reversed pump, origin of the spurious second order term, the comparison
  with the chi uses the even part), 3.2 Non-linear chi analysis (done: extraction from the keys, Eq. chi_from_keys;
  3.2.1 convergence with the k grid, Fig. chi_kgrid; 3.2.2 convergence with the pump intensity, kx12, five intensities
  1e6-2.56e8 kW/cm^2, Fig. chi_pump and Tab. chi_pump with the maximum changes of chi_0, chi_+, chi_- in 10-20 eV of
  the probe grid: 0.20/0.41/0.18% at 4e6, 0.91/1.84/0.73% at 1.6e7, 3.89/7.45/3.11% at 6.4e7, 14.3/25.2/11.4% at
  2.56e8, growth ~ I_P up to 6.4e7 (fifth order), less at 2.56e8; the RT runs at 6e7 have a few % beyond the third
  order near the pump maximum), 3.3 transient absorption from the chi and comparison with the RT results (done
  2026-10-20: Fig. dchi_rt = RT even part at 6e7 vs 4 pi dchi from the kx16 chi at the 5 delays, envelope at the probe
  time and accumulated; details: window 13.1-21.8 eV, keys with 2wP = 3.10 eV and phases with 1.56 eV, derivative term
  of the pump neglected, INVINT correction (with it 1+4pi chi1 = eps_eq of the RT probe-only run: 4.4% rms in 10-25 eV,
  edge -0.015 eV; without it 15.6% and 0.29 eV); in 13.6-21.3 eV rel. rms / ratio of the maxima: probe time
  0.17-0.77 / 0.69-1.70, accumulated 0.17-0.26 / 1.04-1.07, local weight 0.65-1.38; residual ~5% and a shift of
  0.06-0.07 eV at/after the maximum; 3.3.1 third order regime, 3.3.2 high pump intensity: Fig. dchi_rt_6e9 = RT even
  part at 6e9 vs chi with the accumulated envelope only (user's choice): rel. rms 0.96/0.76/0.61/0.42/0.32, chi larger
  by 12-42%, 0.12-0.16 eV lower; the RT 6e9 vs the third order RT (6e7 even x 100, printed only): rms 0.83 -> 0.09,
  20-25% smaller and 0.14 eV higher up to the maximum, third order again at +3.09 fs). 2026-10-26: Sec. 3.3 retitled
  "...: independent particles" (first sentence: IP, as 3.1-3.2); new Sec. 3.4 "...: excitonic effects" (label
  sec:lif_hsex) from the HSEX handoff below: intro (kernel), 3.4.1 equilibrium spectrum and susceptibilities (Fig.
  eq_hsex, bands 3-6 vs 3-12, chi runs: 128 frequencies, damping 0.6 eV, Crank-Nicolson and why, energy map
  correction, checks), 3.4.2 comparison (Figs. dchi_rt_hsex and dchi_rt_hsex_6e9, numbers of the handoff, possible
  reasons of the better agreement than IP). 2026-10-30: new Sec. 3.5 "Dependence on the delay and oscillations at
  2wP (HSEX)" (label sec:lif_delay) from the handoff of 2026-10-29: intro (60 delays of D. Sangalli, bands 3-12, +x
  only), 3.5.1 maps (Fig. maps_hsex), 3.5.2 oscillations at 2wP (DC/AC parts, interference picture and replica of the
  exciton at E_x + 2wP, high-pass Eq. eq:highpass, fit Eq. eq:fringes with |a| and arg a, Fig. ac_hsex, phase and
  amplitude results, other harmonics; Fig. ac_traces_hsex at 12.31 and 15.99 eV with the chi AC part for both envelope
  models: the delay dependence of the fringes tests the accumulated W on the +-2wP terms, see the handoff below),
  closing caveats. Figures from `make_figures.py` (`load_davide`, `highpass`, `hsex_ac_data`, `fig_maps_hsex`,
  `fig_ac_hsex`, `fig_ac_traces_hsex`). 2026-11-13 (laptop session): Fig. maps_ip, the IP counterpart of maps_hsex,
  in the new Sec. 3.3.3 "Maps vs the delay" (label sec:lif_dchi_maps; user's request: all the IP material before the
  HSEX one, `\FloatBarrier` of the package placeins before Secs. 3.4 and 3.5) (`make_figures.py maps_ip`: `ip_maps_data`, plotting shared with maps_hsex in `plot_maps`,
  maps_hsex unchanged pixel by pixel): RT IP set of D. Sangalli (bands 1-15, 61 delays -7.16..+8.09 fs) vs IP chi kx16
  (cubic terms, accumulated envelope, INVINT correction), 13.1-21.8 eV; in 13.6-17.5 eV rel. rms 0.51 (0.59/0.49/0.29
  before/around/after the maximum), RT/chi maxima 0.72 (0.67/0.72/0.87), chi lower by 0.15-0.26 eV; above 18 eV the
  bands above 6 dominate (rel. rms 1.07 in the whole range). Same analysis in `Dchi-neq_Analysis.ipynb`, section
  "Maps vs the delay at the IP level" (after the HSEX maps). Also new figures `chi3_ip` (end of Sec. 3.2.2) and
  `chi3_hsex` (end of Sec. 3.4.1), `fig_chi3` of `make_figures.py`: Im chi_0, chi_+, chi_- as they enter the comparisons
  (IP kx16 0.6 eV with the INVINT correction, 13.1-21.8 eV; HSEX with the energy map removed, 10.95-17.05 eV), plotted
  vs the frequency w of the spectrum (chi_+-(w) = chi_(1,+-2)(w -+ 2wP)). Numbering now: chi3_ip Fig. 5, maps_ip
  Fig. 8, chi3_hsex Fig. 10, maps_hsex Fig. 13. New Sec. 3.5.3 "Origin of the horizontal bands" (label
  sec:lif_delay_bands, figure `dc_hsex` = Fig. 16, `fig_dc_hsex`; vertical lines at E_x = 12.89 eV and E_x + 2wP in
  chi3_hsex): the bands are the DC part chi_0 (98% of the norm of the map, average over the delays of the AC part
  6e-4 of the DC one; RT average vs DC average rel. rms 0.15, maxima 0.90); shape of Im chi_0 (+ at 12.2, - at 12.8,
  + at 13.4 eV, zeros 12.45/13.08) = blue shift + broadening of the exciton line. Text (simple, user's request
  2026-11-16): line chi1(w;S,E_x,Gamma) = S/(E_x - i Gamma - w) (Eq. line_shape_eq), its change by the pump
  (Eq. line_shape) <dchi> = (dS/S) chi1 + (-dE + i dGamma) dchi1/dw = |E_P|^2 chi_0, imaginary parts of the shift
  (antisymmetric) and broadening (symmetric) terms; figure `line_fit_hsex` (Fig. 17, `fig_line_fit_hsex`): left Im eps
  and the fit line + linear background in 12.0-13.8 eV (E_x 12.86 eV, Gamma 0.57 eV, residual 0.6%), right
  4 pi |E_P|^2 Im chi_0 at 6e9 and the fit with three real parameters on that line (12.2-13.8 eV, residual 30%):
  dE 0.6 meV, dGamma 2.3 meV, dS/S 0.2% at 6e7 (0.06 eV, 0.23 eV, 22% at 6e9); dS and dGamma partly correlated.
  Meaning: dE = optical (AC) Stark shift of a pump far below resonance (small, dE/E_x ~ 5e-5 at 6e7); dGamma, four
  times larger, dominant: mixing with the other excitonic states and the continuum (field induced dissociation);
  the negative band is a broadening, not a population bleaching (the pump creates no excitations). (An earlier fit
  with the numerical chi1 and a complex amplitude gave dE 1.2 and dGamma 2.2 meV at 6e7, residual 19%.) Not written (user):
  the IP analog (edge: shift 0.15, broadening 0.13 eV at 6e9, residual 57%) and the dynamical Franz-Keldysh / ponderomotive
  energy (U_p ~ 0.18 eV at 6e9). The resonances of chi_+-: chi_+ at E_x + 2wP ~ 16.0 eV in HSEX (~20.6 eV in IP);
  chi_- at E - 2wP, 14.4 eV in IP, 9.8 eV in HSEX outside the window. Nothing after Sec. 3 is defined:
  do not refer to sections that do not exist. Figures: `Notes/make_figures.py` (registry FIGURES, run on ismhpc from
  ~/work/LiF/Notes with `--out ~/tmp_claude/notes_figures`, then scp the jpeg to Notes/Figures on the laptop and commit
  there; the cluster copy of the repo never commits). Our RT runs at 6e7: only 5 probe times (13-19 fs, tau -2.91 ...
  +3.09 fs); more delays later (each run ~50 min on 1 node, two runs per delay with the reversed pump). A LaTeX comment at the
  end of main.tex keeps notes for later (comparison of the envelope weights; relation between the keys chi_(1,m) and
  the chi of Sec. 1, shifted grids, chi0 from the difference of two runs).

### Reminder for the article (2026-10-20, NOT for the technical notes; since 2026-11-23 see `Paper-PumpProbe-NL-Chi/Outline.md`)
The technical notes are for the discussion with the colleagues; the user does not want these elements there. To be
included in the document that prepares the article:
1. Introduction (goal, the two approaches, LiF, IR pump and XUV probe).
2. Computational details (table or appendix): DFT (functional, lattice, 100 bands, scissor 6.0 eV + stretch 0.05),
   k grids (IBZ points, the 8 symmetries without inversion/time reversal), codes and versions (Lumen 2.1.0, yambo 5.3,
   MPPI), parameters of the chi runs and of the RT runs, intensity -> amplitude E0 = sqrt(4 pi I/c) (1e6 kW/cm^2 ->
   1.194e-4 au); the notes never name the codes.
3. Conclusions and open points (k convergence of the cubic terms above 16 eV, bands above 6 for 18-22 eV, more delays
   at 6e7, the +-2wP terms of the envelope model not derived, residual 5% / 0.07 eV, higher order chi at 6e9).
4. Relation with the simulations of D. Sangalli: our 1-15 6e9 run = his (3e-7); bands 1-15 vs 3-6 (same below 17.5 eV,
   different above 18 eV).
5. Validation of the extraction: AnharmonicOscillator (1e-6-1e-3), chi1 sine vs delta (1-2%).
6. A posteriori broadening: chi(w + i Delta), only the terms linear in the probe (now a comment at the end of main.tex).
7. Silently corrupted frequencies of yambo_nl (appendix, or only the dedicated notebook).
8. Outlook: Delta R/R (the experimental observable, Davide's 72 deg), excitonic (HSEX) runs.

### Model of Sec. 1 of the notes (reference for checking and implementing it)
Atomic units, E(t) = int dw E(w) e^{-iwt} (E(w) = (2pi)^-1 int dt E(t)e^{iwt}), fields along x, delta probe
E_p(t) = E0p delta(t-t_p) -> E_p(w-Omega)/E_p(w) = e^{-i Omega t_p}. chi^neq = (P_Pp - P_P)/E_p = chi1 + dchi with
dchi^(2) = 2 int dOmega e^{-i Omega t_p} chi2(w;w-Omega,Omega) E_P(Omega) and
dchi^(3) = 3 int dOmega e^{-i Omega t_p} int dw1 chi3(w;w-Omega,w1,Omega-w1) E_P(w1)E_P(Omega-w1).
- Monochromatic sine pump E0P sin(wP(t-t_P)), E_P(+-wP) = +-(iE0P/2)e^{+-iwP t_P}, tau = t_p - t_P:
  dchi = (iE0P/2)[chi2_+ e^{-iwP tau} - chi2_- e^{iwP tau}] + (E0P^2/4)[chi_0 - chi_+ e^{-2iwP tau} - chi_- e^{2iwP tau}],
  chi2_+-(w) = 2chi2(w;w-+wP,+-wP), chi_0(w) = 6chi3(w;w,wP,-wP), chi_+-(w) = 3chi3(w;w-+2wP,+-wP,+-wP). In MPPI keys:
  chi_0 = (chi_(1,0)-chi1)/(E0P_run^2/4), chi_+-(w) = chi_(1,+-2)(w-+2wP), chi2_+-(w) = chi_(1,+-1)(w-+wP).
- Gaussian pulse E0P f(t-t_P) sin(wP(t-t_P)), f(t) = e^{-t^2/2sigma^2}: E_P = E^+ + E^-, E^+-(w) = +-(iE0P/2)
  (sigma/sqrt(2pi)) e^{iw t_P} e^{-(w-+wP)^2 sigma^2/2}. Second order: exact, two terms with E^+-. Third order: chi3 taken
  out of the integral over w1 at w1 = +-wP (pump arguments off resonance), Omega dependence kept:
  dchi^(3) = int dOmega e^{-i Omega t_p}[6chi3(w;w-Omega,wP,Omega-wP)S_0 + 3chi3(w;w-Omega,wP,Omega-wP)S_+2
  + 3chi3(w;w-Omega,-wP,Omega+wP)S_-2], S_0 = int dw1 E^+(w1)E^-(Omega-w1) = (E0P^2/4)(sigma/2sqrt(pi)) e^{i Omega t_P}
  e^{-Omega^2 sigma^2/4}, S_+-2 = -(same with Omega -+ 2wP).
- Envelope at the probe time (chi independent of Omega over hbar/sigma): the monochromatic result with f(tau) (second
  order) and f^2(tau) (third order). Valid if hbar/eta << sigma (pump envelope constant during the probe dynamics,
  eta = width of the transitions = total broadening, 0.6 eV in our comparison); underestimates before the pump
  maximum, overestimates after it.
- Accumulated envelope (third order): independent two-level transitions, pump shift d eps(t) = c_eps (E0P^2/4) f^2(t-t_P)
  (dynamical Stark / Franz-Keldysh), response function R_eps(t) = i|d|^2 e^{-i eps t - eta t}; accumulated phase ->
  dR_eps(t) = -i c_eps (E0P^2/4) R_eps(t) int_0^t f^2(tau+t')dt'; the unknown sum_eps(-i c_eps)R_eps(t) = R_0(t)/t is
  fixed by requiring the monochromatic chi_0 (calibration, not a physical case), with chi_0(w) = int_0^inf dt R_0(t)
  e^{iwt}, R_0(t) = (2pi)^-1 int dw chi_0(w) e^{-iwt}. Result dR = (E0P^2/4) W(tau,t) R_0(t),
  W(tau,t) = (1/t) int_0^t f^2(tau+t')dt' = (sqrt(pi) sigma/2t)[erf((tau+t)/sigma) - erf(tau/sigma)], and
  dchi^(3)(w,tau) = (E0P^2/4) int_0^inf dt e^{iwt} W(tau,t)[R_0 - R_+ e^{-2iwP tau} - R_- e^{2iwP tau}] (same W on the
  +-2wP terms: extension, not derived). Limits: W -> 1 (sigma -> inf, monochromatic), W -> f^2(tau) (hbar/eta << sigma).
  Equivalent in frequency: 6chi3(w;w-Omega,wP,Omega-wP) = (1/Omega) int_{w-Omega}^{w} chi_0(w')dw' (version discarded
  from the notes: the user found the time form clearer; useful as an independent numerical check).

### To do after the notes (not started: the user wants to go on with the notes first)
1. Check that `dchi_neq` and `dchi_neq_t` (+ `envelope_weight`, `envelope_conv`) of `Dchi-neq_Analysis.ipynb` implement
   the model above: chi_0 = x3 = (chi_(1,0)-chi1_sin)/(EP**2/4) with the same broadening on both; shifted grids
   (n = 2wP/step = 32, keys (1,+-2) sliced [:-2n] / [2n:]); signs and phases of the +-2wP terms (minus from the sine
   pump, phases with the RT pump frequency `wP_phase`); f^2 = exp(-tau^2/sigma^2) with sigma from the ypp header (field
   width) and t_P of QSFIELD 5SIGMA; W of `envelope_weight('accumulated')` = Eq. above (for s < 0 it returns f^2(tau));
   `envelope_conv` = inverse DFT on the probe grid, times W, direct DFT (period 2 pi hbar/step = 42.7 fs; for the
   (1,+-2) keys the transform is done on the input grid and then shifted: equivalent because a frequency shift is a
   phase in time, to be verified); the INVINT correction applied to dchi at the output frequency (for the shifted
   keys the probe enters at w-+2wP: check whether the energy map and the dt/2 phase are applied consistently); the
   neglected derivative term of the QSFIELD pump. A numerical check: the frequency form above must give the same result.
   Partial check (2026-10-20): `fig_dchi_rt` of `Notes/make_figures.py` implements the formulas of the notes
   independently (`dchi_from_chi`, `envelope_weight`, `time_weighted`, `invint_correction`) and gives the same numbers
   as `dchi_neq`/`dchi_neq_t` (rms and ratios of the maxima of all the weights to the second decimal).
2. DONE (2026-10-20, MPPI f0f8add): class `Transient_Response` in MPPI Optics, see the handoff below.

### Handoff (2026-10-20): use the MPPI class `Transient_Response` in the LiF notebooks (for the session on the cluster)
Goal: replace the local implementations of dchi (`dchi_neq`, `dchi_neq_t`, `envelope_weight`, `envelope_conv` of
`NL_Chi/Dchi-neq_Analysis.ipynb`; `dchi_from_chi`, `envelope_weight`, `time_weighted` of `Notes/make_figures.py`) with
the class of MPPI, which implements the formulas of Sec. 1 of the notes. MPPI f0f8add is already pulled in
`~/Applications/MPPI` (85 tests pass on the cluster). The tutorial is the last section of MPPI `Analysis_Optics.ipynb`.
- API (MPPI units: energies in eV, times in fs, fields in au; `from mppi import Optics as O`):
  `tr = O.Transient_Response.from_Xn(mix, single, broadening=0.3, centrosymmetric=True)` with `mix` the
  `Xn_frequency_mixing` of the P&p runs (X_order (1,2) or (1,3)) and `single` the `Xn_single_frequency` of the sine runs
  on the SAME probe grid (true for the 155-frequency runs). It computes chi1 and the keys with the same broadening (as
  `chi_kgrids` of make_figures), takes E0P_run and wP (1.55 eV) of the runs, checks that the step divides 2wP (32
  steps) and builds chi_0, chi_+- on the output grid `tr.w` (13.1-21.8 eV). `centrosymmetric=True` drops the keys
  (1,+-1) (the k discretization error). `tr.components()` gives chi_0, chi_+, chi_- on `tr.w`.
  `w, dchi = tr.dchi(taus, E0P, pump='accumulated' | 'probe time' | 'monochromatic', sigma=sigma, wP=wP_RT)`:
  taus = t_p - t_P (fs), E0P the RT pump amplitude (au), sigma the FIELD envelope width (fs, FWHM/(2 sqrt(2 ln 2)) of
  the ypp/yambo header, as in `pump_center`), wP = 1.56 eV of the RT runs for the phases only (the grid shift always
  uses the 1.55 eV of the chi runs, as `wP_phase` did). dchi has shape (len(taus), len(w)), Delta eps = 4 pi dchi.
  Arrays constructor for the cases without a common grid (e.g. the 39-frequency pump tests vs the 155 sine run):
  `O.Transient_Response(freqs_eV, chi1, keys, E0P_run, wP_eV, centrosymmetric=True)` with chi1 at the matching
  frequencies (as in `chi_pumps_kx12`; same broadening on chi1 and keys).
- NOT in MPPI (user's decisions): the INVINT correction (keep `invint_correction` here and apply it to the output as
  now, `4*np.pi*invint_correction(w, dchi)`, dt = 0.01 fs); the derivative term of the QSFIELD pump (neglected); the
  'local' weight f^2(tau+t) (the notes quote its result: keep a local version only if that number is still computed);
  the accumulated envelope for the second order terms (ValueError; irrelevant here, LiF is centrosymmetric). The class
  uses the pump E0P f sin(wP(t-t_P)): the minus sign of QSFIELD PHPI90 does not change the third order.
- Already checked by the MPPI session (2026-10-20, on the cache `~/tmp_claude/notes_figures/chi_kgrids_0.30.npz`,
  kx16, arrays constructor, taus -2.91 ... +3.09 fs, E0P 9.25e-4, sigma 3.219 fs, wP 1.56 eV): the class gives the
  dchi of `dchi_from_chi` on the same output grid (91 frequencies, 13.10-21.82 eV) with max |difference| / max |dchi|
  2e-9 (probe time) and 3.5e-9 (accumulated). So the numbers of Sec. 3.3 of the notes do not change. In the notebook,
  check also `from_Xn` against the current chi (same broadening) and the old `dchi_neq`/`dchi_neq_t`, and report to the
  user before deleting the old functions; keep the RT side (`load_rt_runs`, `rt_eps`, `rt_even`, `compare`,
  `reflectivity`, plots) here.
- Workflow: edit and run the notebooks on the cluster (analysis notebooks may be executed on the login node, see
  "Cluster ismhpc"); commit and push from the cluster only with the user's go; the laptop session does not edit these
  files in the meantime.

Outcome (2026-10-20, CLI session on the cluster): checks before the change, max |difference| / max |dchi|: `from_Xn`
(broadening 0.3) gives exactly the chi_0, chi_+- of the notebook on the same output grid; 'probe time' vs `dchi_neq`
(62 delays of D. Sangalli and our 5) 2e-9, 'probe time'/'accumulated' vs `dchi_neq_t` 2e-9/3.5e-9 (only constants,
e.g. wP of the runs 1.550000148). Done: `Dchi-neq_Analysis.ipynb` builds `tr = O.Transient_Response.from_Xn(freq_mix,
single, broadening=0.3, centrosymmetric=True)` in the chi cell (`chi1_sin`, `freqs`, `EP` taken from `tr`), uses
`tr.dchi(..., pump='probe time'|'accumulated', sigma, wP=1.56)` + `invint_correction`; `dchi_neq`, `dchi_neq_t`,
`envelope_weight`, `envelope_conv` removed; the local weight is kept as `dchi_local` (on `O.Utils.time_weighted`, with
5e-10 from the old one) and the test with other weights on the (1,+-2) terms is done with two instances (only chi_0,
only chi_+-); markdown cells point to the class. `make_figures.py`: `envelope_weight`, `time_weighted`, `dchi_from_chi`
replaced by the arrays constructor + the same `dchi_local`. Notebook re-executed: all the printed numbers identical to
the previous version; `dchi_rt` and `dchi_rt_6e9`: printed numbers identical and jpeg identical pixel by pixel.

### Handoff (2026-10-26): new section of the notes, RT vs chi with the HARTREE+SEX dynamics (for the laptop session)
DONE (2026-10-26, laptop session): Sec. 3.4 of `Notes/main.tex`, figures copied to `Notes/Figures`.
Results of the CLI session on the cluster, to be written as a new part of Sec. 3 of `Notes/main.tex` (excitonic level:
same comparison of Sec. 3.3, RT third order vs 4 pi dchi from the chi, with the HSEX dynamics). Structure and level of
detail to be agreed with the user. Sources: markdown cells of `Dchi-neq_Analysis.ipynb` (section "Excitonic level:
HARTREE+SEX", with the final "Outcome" cell) and of `YamboNL_Analysis.ipynb` (sections "RT pump-probe runs with
HARTREE+SEX", "Non-linear chi with HARTREE+SEX", the broadening tests, "... with HARTREE+SEX and CRANKNIC").
Figures (2026-10-26, `Notes/make_figures.py`, made on the cluster in `~/tmp_claude/notes_figures_new`, to be copied
to `Notes/Figures` on the laptop: `scp ismhpc:tmp_claude/notes_figures_new/{eq_hsex,dchi_rt_hsex,dchi_rt_hsex_6e9}.jpeg`):
`eq_hsex` (Im/Re eps at equilibrium, 8-20 eV: RT HSEX probe-only, 1 + 4 pi chi1 HSEX with the CRANKNIC correction,
RT IP for reference), `dchi_rt_hsex` (as `dchi_rt`: 5x2 panels Re/Im Delta eps, 11-17 eV, RT third order = even part
at 6e7 vs chi with the envelope at the probe time and accumulated), `dchi_rt_hsex_6e9` (as `dchi_rt_6e9`: RT even
part at 6e9 vs chi accumulated). `make_figures.py` has `rt_id(..., level='hsex')`, `rt_even(pump_int, level)`,
`cranknic_correction`, `chi_hsex()` (Transient_Response of the CRANKNIC runs) and `fig_dchi_rt(..., level='hsex')`
(no local weight); its printed numbers are the ones below; `dchi_rt`/`dchi_rt_6e9` unchanged (jpeg identical).
- Physics/setup. HARTREE+SEX = Hartree plus statically screened exchange in the dynamics (time dependent
  Bethe-Salpeter level, excitons). Collisions of D. Sangalli for the bands 3-6 (`coll-par-cv_3-6B_X59RL-50B_noSM_H339RL_kpar`:
  c-v scattering only, static screening with 59 RL and 50 bands, no small-q correction, Hartree 339 RL; COLLCut 0),
  the same of his `td-hsex-cv-ber_*` RT runs (which use bands 3-12). kx16, bands 3-6, same scissor. Lumen `bug-fixes`.
- Equilibrium (RT probe-only, smoothing 0.6 eV): HSEX exciton at 12.92 eV (first max of Im eps 2.35; half-height
  edge 12.26 eV) vs IP edge 15.87 eV, first max 17.47 eV (Im eps 1.62). Our bands 3-6 HSEX vs D. Sangalli's 3-12 HSEX:
  same edge/peak position (12.20/12.82 eV) but his peak is higher (Im eps 3.01) and Re eps(8 eV) 2.45 vs 1.55: rel.
  rms of Im eps 36% in 10-20 eV (IP 3-6 vs 1-15: 4.6%), i.e. the bands above 6 matter much more with the excitonic kernel.
- RT runs (`kx16_nb100_NoTr_E100/rt-hsex-*`): identical to the IP RT runs of Sec. 3.1 but with HSEX (CRANKNIC 3 as,
  40 fs, no damping, delta probe at t_p 13-19 fs, tau = -2.91, -1.41, +0.09, +1.59, +3.09 fs; QSFIELD pump 1.56 eV,
  sigma 3.219 fs, 6e7 and 6e9 kW/cm^2 along +-x, pump-only and probe-only references), smoothing 0.6 eV, even/odd
  parts in the pump field. Odd/even (max in 11-17 eV): 0.44-1.29 at 6e7 (spurious second order as large as the third
  order, as in IP), 0.04-0.09 at 6e9. RT 6e9 even vs 100 x 6e7 even (rms / ratio of the maxima / shift): 0.40/0.64/-0.07 eV,
  0.40/0.65/-0.09, 0.32/0.74/-0.06, 0.17/0.87/-0.02, 0.06/0.95/-0.01 at the five delays: beyond third order up to the
  maximum (26-36% smaller), third order again at +3.09 fs (as in IP, where it was 20-25% smaller and 0.14 eV higher).
- chi runs: sine + P&p (pump 1e6 kW/cm^2, 1.55 eV), 128 probe frequencies 7.85-20.153 eV, step wP/16 (2wP = 32 steps),
  **damping 0.6 eV in the dynamics** (no a posteriori broadening, unlike the IP chi: 0.3 + 0.3), NLtime 40 fs, NLstep
  0.01 fs, **integrator CRANKNIC**; output grid of the transient response 10.95-17.05 eV (comparison window 11-17 eV,
  around the exciton; the IP comparison used 13.6-21.3 eV). Tests: NLtime converged (fit truncated at 30-50 fs vs 60
  fs: chi_0 2e-3, keys (1,+-2) 5-7e-3 of the max); pump 4e6 vs 1e6: chi_0 0.12%, chi_+- 0.3-0.4% (1e6 perturbative).
  Runs clean (no corrupted frequency).
- Integrator (a technical point worth a paragraph or a footnote): the first HSEX chi runs with INVINT (as for IP) were
  much broader than the RT (like a 1 eV smoothing). Delta tests without damping vs the RT probe-only run: INVINT with
  the SEX kernel adds a spurious broadening of the exciton proportional to the step (extra 0.39 / 0.19 / 0.09 eV at
  NLstep 0.01 / 0.005 / 0.0025 fs; rel. rms 24% / 14% / 7.5%), absent in IP (INVINT 0.01 fs = RT within 3%). The
  damping itself behaves as expected (uniform dephasing: delta with damping 0.6 = delta without damping smoothed by
  0.59 eV, 2.4%; = chi1 of the sine runs within 0.1%). CRANKNIC (midpoint Hamiltonian) with 0.01 fs has no such
  broadening: delta run = RT probe-only within 0.7% after the static energy map E_eff = (2 hbar/dt) arctan(E dt/2hbar)
  only; CRANKNIC has no field delay dt/2 (adding the phase w dt/2 gives 10%). Hence the correction of the CRANKNIC chi
  is `cranknic_correction`: chi(w_eff), energy map only (the INVINT one is chi(w_eff) e^{-i w_eff dt/2}); applied to
  chi1 and to 4 pi dchi at the output frequency. Cost: CRANKNIC ~1.75-2x INVINT (8.5-9.5 h per run on 1 node).
- Equilibrium check: 1 + 4 pi chi1 (CRANKNIC) vs RT probe-only (smoothing 0.6 eV) in 10-20 eV: rel. rms 4.1% and
  edge shift +0.043 eV without correction, 0.46% and +0.004 eV with `cranknic_correction`. The smoothing equivalent to
  the damping 0.6 eV is 0.598 eV: damping and smoothing are equivalent as in IP.
- Main result, pump 6e7, RT even part vs 4 pi dchi (with `cranknic_correction`), 11-17 eV, rel. rms / ratio of the
  maxima / best shift (eV):
    tau -2.91: probe time 0.40/0.59/0.00,  accumulated 0.03/1.01/0.00
    tau -1.41: probe time 0.11/0.94/0.00,  accumulated 0.02/1.00/0.00
    tau +0.09: probe time 0.31/1.42/+0.02, accumulated 0.03/1.03/0.00
    tau +1.59: probe time 0.84/2.22/+0.03, accumulated 0.08/1.10/+0.01
    tau +3.09: probe time 1.58/3.56/+0.04, accumulated 0.16/1.21/+0.02
  The accumulated envelope reproduces the RT third order at 2-3% up to the pump maximum (IP: rms 0.17-0.26 in 13.6-21.3 eV), then
  overestimates by 10-20%; the envelope at the probe time fails as in IP (0.59-3.56). Without the correction the
  accumulated rms is 0.18-0.27 with a rigid shift of 0.05 eV.
- Pump 6e9, RT even part vs chi (accumulated, corrected): 0.58/1.58/+0.06, 0.58/1.55/+0.06, 0.43/1.39/+0.06,
  0.26/1.26/+0.04, 0.22/1.26/+0.02: chi larger by 26-58%, RT beyond the third order (consistent with the 6e9 vs 6e7 x
  100 numbers above). Same qualitative picture as IP (chi larger by 12-42%, 0.12-0.16 eV lower).
- Not for the notes (kept in the notebooks): the INVINT HSEX chi runs (`...-sin-nltime_40`, kept on disk) and their
  comparison with two RT smoothings (0.6 and 0.976 eV).

### Handoff (2026-10-29): RT vs chi maps and the oscillations at +-2wP, HSEX (for the laptop session)
DONE (2026-10-30, laptop session): Sec. 3.5 of the notes; the three figures made by the laptop session on the cluster
with `make_figures.py maps_hsex ac_hsex ac_traces_hsex` (numbers identical to the notebook; RT high-pass vs chi AC
rel. rms 0.38 in 11-17 eV, 0.39 in the notebook on the whole output grid). New result (user's agreement, the traces
figure was kept for it): the delay dependence of the fringes distinguishes the envelope models, unlike |a| and arg a at
the pump maximum. Centroid in the delay of the AC power (11-17 eV) / rms width: RT high-pass -0.84 / 1.94 fs, chi AC
accumulated -0.89 / 1.70 fs, probe time 0.00 / 1.62 fs; RT vs chi (same filter), rel. rms / ratio of the norms, tau <
-1.5 fs: accumulated 0.40 / 0.98, probe time 0.66 / 1.38 (|tau| < 1.5: 0.38/0.92 vs 0.40/0.85; tau > 1.5: 0.49/1.17 vs
0.47/0.77). So the RT supports the accumulated W on the +-2wP terms (the extension not derived in Sec. 1.5). For the
cluster session: the "Envelope model" bullet of the outcome cell of `Dchi-neq_Analysis.ipynb` ("the two models differ
little") holds only for |a| and arg a at the pump maximum; add these numbers there.
User's decision: the content of the last two sections of `Dchi-neq_Analysis.ipynb` ("Maps vs the delay: RT of
D. Sangalli vs the HSEX chi" and "Oscillations at +-2wP: RT vs the AC part of the chi (HSEX, pump 6e9 kW/cm^2)") goes
at the END of the notes (after Sec. 3.4; structure and level of detail to be agreed with the user). Sources: the
markdown cells of those sections (method, formulas, two "Outcome" cells). Only Delta Im eps for now: Delta R/R is left
aside (user's choice, 2026-10-29). Figures: NOT yet in `Notes/make_figures.py`; ask the cluster session to add them
(the three figures of the two sections: maps, 2wP panels, traces vs the delay) once the structure is agreed.
- Data. RT: HSEX runs of D. Sangalli (`td-hsex-cv-ber_*`, bands 3-12, same collisions as ours, QSFIELD 1.56 eV, sigma
  3.219 fs, 6e9 kW/cm^2 along +x only, so the total response and not the even part; smoothing 0.6 eV), 61 runs: the
  reference at -10.66 fs and 60 delays -7.41..+7.34 fs, step 0.25 fs (5.3 points per period of 2wP, 1.33 fs). chi: the
  HSEX CRANKNIC chi (bands 3-6, `cranknic_correction`), accumulated envelope, same pump, delays and reference. 11-17 eV.
- Maps (Delta Im eps, rel. rms / ratio of the maxima RT/chi): all delays 0.21/0.80; tau < -1.5 fs 0.23/0.80;
  |tau| < 1.5 fs 0.18/0.85; tau > 1.5 fs 0.24/1.12. Same structures (bleach 12.8 eV, induced absorption 13.4 eV,
  bands at ~15 and ~16 eV, fringes at 2wP with the same tilt), same shape at tau = 0.09 fs. With our RT 3-6 (even part)
  the chi were 26-58% larger: the RT 3-12 is 20-30% larger than the RT 3-6 at 6e9, so the better agreement is partly a
  compensation between the bands above 6 and the orders above the third. The chi map is third order (6e7 = 6e9/100).
- Oscillations: dchi = (E0P^2/4)[chi_0 - chi_+ e^{-2i wP tau} - chi_- e^{2i wP tau}]; DC part chi_0 (follows the
  envelope, the cycle average), AC part chi_+- (fringes, period pi/wP = 1.33 fs because the third order is even in
  E_P; seen only with a probe shorter than the pump cycle). Physical picture discussed with the user: interference
  between the direct probe absorption at w and the three-photon path (probe photon at w -+ 2wP plus two pump photons);
  the tilt of the fringes comes from the energy dependence of the phase of chi_+- (mixing of their real and imaginary
  parts); the maxima of the 2wP amplitude are near the exciton (12.3 eV) and at 16.0 eV ~ E_x + 2 hbar wP = 16.04 eV
  (replica of the exciton: chi_+ is resonant at w - 2wP = E_x), the minimum at ~14.6 eV ~ E_x + hbar wP. The relation
  with the dynamical Franz-Keldysh effect (Volkov et al., PRB 107, 184304 (2023)) was discussed but put aside by the
  user: do not write it without asking.
  - chi AC part: `Transient_Response` with the key (1,0) = chi1 (chi_0 = 0) and the keys (1,+-2), accumulated envelope.
  - RT AC part: high-pass in the delay, y minus its Gaussian smoothing (width s = 0.55 fs: keeps 3% of the 2wP
    oscillation, ~all of the envelope part). Check on the chi map: high-pass of the full map vs exact AC part 9.6% rms
    (3.9% from the attenuation of the AC part), 2wP amplitude kept 96%, phase unchanged (<= 0.005 rad).
  - 2wP component: at each energy y(tau) ~ f^2(tau) Re[a e^{2i wP tau}] = f^2 |a| cos(2 wP tau + arg a), f^2 =
    exp(-tau^2/sigma^2) fixed; a = 2 sum_i y f^2 e^{-2i wP tau_i} / sum_i f^4 (|tau_i| < 6 fs; least squares fit with
    the 4wP cross term neglected). |a| = amplitude of the fringes at the pump maximum (a weighted average: the true
    envelope is asymmetric and peaks slightly before tau = 0); arg a fixes the crests, tau_k = (2 pi k - arg a)/2wP
    (0.1 rad = 0.02 fs); its slope gives the tilt, dtau_k/dw = -(d arg a/dw)/2wP; a phase jump of ~pi where |a| -> 0
    (14.6 eV) = fringes in antiphase above and below. The figure of the traces vs the delay at 12.3, 13.5, 15.5,
    16.0 eV shows the RT points, their fit and the chi AC part (it explains |a| and arg a).
  - Results: phase RT = chi within 0.01-0.26 rad where the component is large (12.0-13.7, 15.0-16.3 eV; 0.44 rad at
    15.0 eV near the minimum): tilt and change of sign are those of chi_+-. Amplitude: map rel. rms 0.39, ratio of the
    maxima 0.88; RT/chi (same filter) 0.82 at 12.3 eV, 1.01 at 16.0 eV, 1.45 at 13.95 and 0.64 at 15.0 eV (RT minimum
    deeper and narrower); by delay window (median) 0.91 before the maximum, 0.82 around it, 1.08 after it (RT reduced
    near the pump maximum, beyond the third order as the DC part). Envelope model: probe time vs accumulated |a|
    0.98-1.09, phase <= 0.06 rad (insensitive, unlike the DC part). Other components of the RT: wP 13%, 3wP 7%, 4wP 5%
    of the 2wP one (n = 1, 3 odd in the pump field: spurious terms, pump along +x only; n = 4 fifth order, small).
  - Caveats: bands 3-12 (RT) vs 3-6 (chi), so the amplitude agreement is partly a compensation and the phase is the
    clean test; our RT runs (5 delays 1.5 fs apart) do not resolve the 2wP oscillations (a third order comparison at
    6e7, even part, needs delays with a step <= 0.3 fs around the pump maximum).

### Handoff (2026-10-19): kx12 pump test at higher intensities (for the CLI session on the cluster)
Prepared by the laptop session; the user launches it from the cluster session. Goal: extend Fig. 4 of the notes
(Sec. 3.2.2, chi_0 extracted with different pump intensities, kx12) beyond 1.6e7 kW/cm^2, to see how the fifth (and
higher) order terms projected on chi_0 grow. New section of `YamboNL_Analysis.ipynb` after the kx12 pump test,
"Pump intensity test on the kx12 grid at higher intensities": dataset `study_pump_kx12_high`, two P&p runs on kx12
with the 39 frequencies of the test grid and the pump 6.4e7 and 2.56e8 kW/cm^2 (8 E_P and 16 E_P), `num_tasks=2`
(two nodes on all12h at the same time, 1-2 h each; check that no more than 3 nodes are in use). `fmt_int` now uses 3
significant digits (ids `EP_6.4e7` and `EP_2.56e8`; the ids of the existing runs do not change).
1. `cd ~/work/LiF && git pull`; dry run: `cd NL_Chi && ~/miniconda3/bin/python ~/tmp_claude/launch_dataset.py
   study_pump_kx12_high --dry` (prints the two ids and skip flags, submits nothing).
2. Launch: `nohup ~/miniconda3/bin/python ~/tmp_claude/launch_dataset.py study_pump_kx12_high >
   ~/tmp_claude/pump_kx12_high.log 2>&1 &`; monitor with `squeue -u $USER` and the job outputs.
3. Check the corrupted frequencies of both runs (kx12 runs had silently wrong groups of frequencies, see the section
   "Restart of the corrupted frequencies"): the old criterion |chi_(1,0) - chi1|/|chi1| > 1e-2 does not work at these
   intensities (the third order term is large). Use max|P(t)| of each frequency (`YamboNLDBParser(...).Polarization`):
   it is dominated by the response to the pump and almost the same at all the frequencies; a corrupted group (indices
   with the same remainder modulo the number of `NL_CPU` w-groups, usually from its 3rd frequency on) has it reduced by
   20-50%. Cross-check with chi_0 at the same frequencies of the 1.6e7 run (the change must grow smoothly with I_P).
   Repair with the restart mechanism of that section (`backup_run_files`, `remove_fragments`, `missing_fragments`,
   restart with `skip=False, clean_restart=False, activate_BeeOND=False`), adding the cells to the notebook.
4. Figure: `cd ~/work/LiF/Notes && LIF_NL_CHI=$HOME/work/LiF/NL_Chi ~/miniconda3/bin/python make_figures.py chi_pump
   --out ~/tmp_claude/notes_figures` (it adds the new intensities to the cache `chi_pumps_kx12.npz` and prints the
   median changes of chi_0, chi_+ and chi_- w.r.t. 1e6). Report the numbers to the user; the laptop session copies
   `chi_pump.jpeg` and updates the notes (the right panel may need a log scale with five intensities).
5. If the notebook was modified on the cluster (restart cells), commit and push it from the cluster with the user's
   go; the laptop session does not edit `YamboNL_Analysis.ipynb` in the meantime.

Outcome (2026-10-19, CLI session on the cluster): both runs done (jobs 59718/59719, 1h19). 6.4e7 correct at all the 39
frequencies (max|P| within 0.6% of the neighbours). 2.56e8: group 2 corrupted from its 3rd frequency (indices 10, 14,
..., 38, max|P| 63%), as in the 1.6e7 run; the restart with NL_CPU 4.8 (job 59720) repaired 10 and 14 but the group
was corrupted again from its 3rd frequency (18-38, 75%); the remaining 6 were recomputed by the chunk repair (2 per
job, jobs 59721-3), all correct (within 0.2%). Wrong fragments kept as `_corrupted` / `_corrupted_repair1`, backups
`_backup_orig` / `_backup_repair1`; cells in the section "Repair of the kx12 run with pump 2.56e8" of the notebook
(`chunk_repair` is now defined in a cell of its own, which `launch_dataset.py` always executes). `chi_pump.jpeg` in
`~/tmp_claude/notes_figures` (cache updated). Changes w.r.t. 1e6 in 10-20 eV (chi_0 mean % of the max / median
relative; chi_+ and chi_- median relative): 4e6 0.05/0.19%, 0.25%, 0.55%; 1.6e7 0.25/1.0%, 1.1%, 2.3%; 6.4e7
0.93/3.8%, 3.6%, 6.1%; 2.56e8 3.35/12.5%, 11.0%, 21.4%. From 1.6e7 on a factor 4 in I_P multiplies the change by
3.5-3.8 (~ I_P: fifth order projected on the chi); the change is concentrated in 17-21 eV (peak ~18.5 eV, 14% of the
max at 2.56e8); chi_- changes about twice as much as chi_0 and chi_+. The linear scale of the right panel is still
readable (the 4e6 curve is flat at zero).

## Article (`Paper-PumpProbe-NL-Chi/`, started 2026-11-23; folder renamed from `PumpProbe-NL-Chi` on 2026-11-30)
Provisional title: "Understanding pump and probe signal from excitonic non linear response functions". Target Phys.
Rev. B (revtex4-2 reprint, can be changed later). The plan (structure, figures, decisions, open points) is in
`Paper-PumpProbe-NL-Chi/Outline.md`, which also keeps the original draft of the user verbatim: read it before working on the
article and update it when a decision is taken.
- Files: `main.tex` (revtex4-2, `\input{macros.tex}`; ALL the text of the article is in `main.tex`, no separate files
  for the sections: user's request, 2026-11-24), `macros.tex` (the notation macros of `Notes/header.tex`: keep the two
  in sync), `biblio.bib` (started as a copy of `Notes/biblio.bib`; apsrev4-2, revtex writes `mainNotes.bib`,
  ignored), `Figures/` (jpeg), `make_figures.py`, `Outline.md`.
- Relation with the notes: text and figures may be copied from `Notes/` (duplication accepted), but the text of the
  article is independent (selected and rewritten). Unlike the notes, the article names the codes and gives the
  computational details ("Reminder for the article" above). Authors: M. D'Alessandro, C. Attaccalite, M. Grüning, D. Sangalli;
  D. Sangalli writes the introduction.
- Figures (since 2026-11-30, two steps): (1) `Paper-PumpProbe-NL-Chi/export_data.py`, on ismhpc, loads
  `Notes/make_figures.py` as the module `notes` (importlib: same file name) and writes one npz file per figure
  (`rt_setup`, `eq_hsex`, `chi3_hsex`, `dchi_cuts`, `maps`, `line_fit`; ~1.3 MB in all). New calculations go in
  `Notes/make_figures.py` as data functions, so that the two documents show the same numbers. Run it from a copy of
  the two scripts with the repo layout (`~/tmp_claude/paper_work/{Notes,Paper-PumpProbe-NL-Chi}`) with
  `LIF_NL_CHI=$HOME/work/LiF/NL_Chi` and `--out ~/tmp_claude/paper_data`, then scp the npz files to
  `Paper-PumpProbe-NL-Chi/Data` on the laptop. The npz files ARE tracked in git (user's choice, 2026-11-30, although the
  repo is public). (2) `Paper-PumpProbe-NL-Chi/make_figures.py` reads only the npz files (numpy + matplotlib, no MPPI)
  and runs on the laptop (`C:/Users/Marco/miniconda3/python.exe make_figures.py [names]`): vector PDF files in
  `Figures/` (color maps rasterized inside), Computer Modern fonts as revtex, column 3.375 in / page 7.0 in; the
  figure PDFs are tracked (exception `!Paper-PumpProbe-NL-Chi/Figures/*.pdf` in `.gitignore`).
- Workflow as for the notes: written on the laptop, compiled in place with `latexmk -pdf main.tex` (check the log; PDF
  and auxiliary files not tracked); data, notebooks and figures on the cluster.
- Agreed with the user (2026-11-23): Sec. 2 general (no LiF, no codes), everything specific in Sec. 3; Sec. 1.4 of the
  notes merged into the pulsed pump (Eq. 17 and the definitions of chi_0, chi_+- stay in the text, as the limit of the
  envelope at the probe time); envelope at the probe time short in the text, the derivations of both envelope models in
  an appendix; HSEX level only (IP at most one sentence or the Supplemental Material); reference figure of Sec. 3 = map
  RT vs chi with the same approximations in both (bands 3-6, HSEX, pump 6e7, even part of the RT): new runs, handoff
  below. Pending (user's decision): convergence in k and bands at the HSEX level (all the tests are at the IP level).

### Handoff (2026-11-23): HSEX RT runs on a dense delay grid (for the CLI session on the cluster)
Prepared by the laptop session; the user launches it from the cluster session of this project, which manages the runs.
Goal: the reference figure of Sec. 3 of the article, the analog of Fig. 13 of the notes (`maps_hsex`: RT of D. Sangalli,
bands 3-12, 6e9 along +x only, vs the chi) with the same approximations in the RT and in the chi: bands 3-6, HSEX, kx16,
the same collisions, pump 6e7 kW/cm^2 (third order regime), even part of the RT (pump along +x and -x) vs the HSEX
CRANKNIC chi. It also gives the third order comparison of the oscillations at 2wP, which the 5 delays of our runs (1.5 fs
apart) cannot resolve (caveat of Sec. 3.5.2 of the notes).
1. Runs. `NL_Chi/YamboNL_Analysis.ipynb`, new section at the end, "RT pump-probe runs with HARTREE+SEX on a dense delay
   grid (bands 3-6, pump 6e7)": dataset `study_rt_hsex_delays` (`num_tasks=3`, `run_dir=rt_dir`, postprocessing
   `PP.yambo_parse_data`) with `append_rt_hsex(study, 6.e7, t_p, pump_sign=s)` (section "RT pump-probe runs with
   HARTREE+SEX") for s = +1, -1 and the 41 probe times `t_p = np.round(np.arange(11.0, 21.0 + 1e-6, 0.25), 2)` fs:
   tau = t_p - 15.909 = -4.91..+5.09 fs, on the same 0.25 fs grid as the RT runs of D. Sangalli (t_p = 8.50 + 0.25 k).
   82 ids (e.g. `rt-hsex-bands_3-6-EP_6e7-neg-tp_11.25-Pp`); the 10 at the old probe times (13.00, 14.50, 16.00, 17.50,
   19.00) exist and are skipped by `skip=True`: 72 new runs. The pump-only (`rt-hsex-bands_3-6-EP_6e7[-neg]-P`) and
   probe-only (`rt-hsex-bands_3-6-tp_10.00-p`) references exist. Same input as the existing HSEX RT runs
   (`build_rt_input([3,6], 6e7, t_p, pump_sign, corr='SEX')`, collisions `coll_hsex` as second `-J`, `code_rt` = 1
   node), Lumen `bug-fixes` build.
2. Before launching (report to the user): wall time of the existing `rt-hsex-*` runs (sacct or the job outputs; the IP
   RT runs took ~50 min) and size of one run folder (`du -sh`) times 72 vs the home quota (19.5 GB); dry run
   `~/tmp_claude/launch_dataset.py study_rt_hsex_delays --dry` (check that the launcher executes the cells that define
   `fmt_int`, `yambo_nl_code`, `rt_dir`, `build_rt_input`, `rt_id`, `code_rt`, `coll_hsex`, `append_rt_hsex` without
   running the old datasets; adapt it if needed). At most 3 nodes in use at the same time, counting the other jobs
   (~72 node-hours if ~1 h per run: about one day). Launch with the user's go, with `nohup` as for the other datasets.
3. Checks: every run complete (40 fs of polarization); even and odd parts at the 5 old probe times unchanged (same
   runs); Delta eps smooth vs tau for each pump sign (no isolated anomalies); odd/even ratio at 6e7 as before (0.44-1.29
   in 11-17 eV). Anything wrong: tell the user (and, if it looks like a yambo_nl problem, write the note for the
   sysadmin session as for the corrupted frequencies).
4. Analysis. `NL_Chi/Dchi-neq_Analysis.ipynb`, new section after "Maps vs the delay at the IP level": "Maps vs the delay:
   RT third order (even part, bands 3-6, pump 6e7) vs the HSEX chi", with the tools of the HSEX sections (`hsex_id`,
   `nl_eps`, `nl_delay`, `on_wh`, `pump_h[6e7]`, `tr_h`, `cranknic_correction`, `chi_runs_hsex`, `highpass`, `demod`):
   - RT: Delta eps = eps[P_Pp - P_P] - eps_eq (smoothing 0.6 eV, reference the probe-only run) for both pump signs at
     the 41 delays (tau from `nl_delay`); even and odd parts; maps of Delta Im eps (and Delta Re eps) in 11-17 eV.
   - chi: 4 pi dchi at the same delays with the pump of the RT runs at 6e7, accumulated envelope and envelope at the
     probe time, `cranknic_correction`.
   - Numbers: rel. rms / ratio of the maxima RT even / chi (and best rigid shift) in the delay windows all, tau < -1.5,
     |tau| < 1.5, tau > 1.5 fs, for both envelope models; max|odd|/max|even| vs tau.
   - DC/AC: high-pass in the delay (s = 0.55 fs) and the 2wP fit (`demod`; the window |tau| < 6 fs of the 6e9 analysis
     limited to the available delays) on the RT even part vs the AC part of the chi (both envelope models): |a|, arg a,
     their ratio and difference where the component is large, centroid and width in the delay of the AC power, as in
     the section "Oscillations at +-2wP". Check that the even part has no components at wP and 3wP in tau and that the
     odd part has them (spurious second order: carrier phase at wP). Delay average of the RT even part vs the DC (chi_0)
     term, as in `fig_dc_hsex` of `Notes/make_figures.py`.
   - Markdown "Outcome" cell with the numbers; report them to the user (who brings them to the laptop session).
5. Figure: NOT now. Once the numbers are agreed, the laptop session asks for it in `Paper-PumpProbe-NL-Chi/make_figures.py`
   (style of the article), with its data function in `Notes/make_figures.py`.
6. Commit and push the two notebooks from the cluster only with the user's go; in the meantime the laptop session does
   not edit them (it works on `Paper-PumpProbe-NL-Chi/` and `Notes/`).

Outcome (2026-11-24, CLI session on the cluster): 72 runs done (jobs 62383-62472, 48-66 min each, all complete, no
anomaly vs the delay; the launcher's final `PP.yambo_parse_data` raised a harmless `TypeError`). Section added at the
END of `Dchi-neq_Analysis.ipynb` (it uses `highpass`, `demod`, `tr_h_ac` of the section "Oscillations at +-2wP"), with
an "Outcome" cell. Numbers (11-17 eV, RT even vs chi): maps, accumulated envelope, rel. rms / ratio of the maxima all
0.04/1.00 (shift +0.003 eV), tau < -1.5 0.04/1.00, |tau| < 1.5 0.03/1.00, tau > 1.5 0.09/0.91 (per delay 0.02-0.06
up to tau = 1.3 fs, up to 0.20 in the tail); probe time 0.40/0.88 (0.61/1.15 before, 0.54/0.45 after). max|odd|/max|even| 0.39-1.30
(1.1-2.1 at the last 4 delays). 2wP at the third order: phase RT = chi_+- within 0.08 rad and |a| ratio 0.92-1.05
(median 0.97) in 12.0-16.3 eV; AC map rel. rms 0.19 (accumulated) vs 0.33 (probe time); AC power centroid / width RT
-0.89/1.73 fs, chi accumulated -0.84/1.64, probe time 0.00/1.60 fs. Even part only 2wP, odd part only wP (<= 1% other
harmonics). Delay average of the RT even part = chi_0 (DC) term within 3%. Figure for the article: not yet (step 5).

### Handoff (2026-12-01): HSEX chi on the kx8 and kx12 grids (for the CLI session on the cluster)
Prepared by the laptop session; the user launches it from the cluster session. Goal: the convergence with the k grid at
the HSEX level, for Appendix B of the article ("Convergence with the k grid"): the spurious key chi_(1,1) (and
chi_(1,-1)) must decrease with the grid as in IP (Fig. 3 of the notes: factor ~2 kx8 -> kx12, ~3 kx12 -> kx16), without
showing IP results in the article; the same runs also give chi1, chi_0, chi_+- on three grids (the pending point "k
convergence at the HSEX level" of `Paper-PumpProbe-NL-Chi/Outline.md`). The kx16 HSEX CRANKNIC runs exist (sine and P&p,
section "Non-linear chi with HARTREE+SEX and CRANKNIC" of `YamboNL_Analysis.ipynb`); kx8 and kx12 need the collisions
and the same two runs.
1. Collisions (bands 3-6) on `kx8_nb100_NoTr_E100` and `kx12_nb100_NoTr_E100`: only the kx16 ones exist (copied from
   D. Sangalli). Compute them from scratch with Lumen (user's preference for clean runs), static screening included,
   with the input of D. Sangalli (`kx16_nb100_NoTr_E100/coll-par-cv_3-6B_X59RL-50B_noSM_H339RL_kpar/coll_coll-par-...`):
   runlevels `collisions` + `em1s`, `Chimod= "HARTREE"`, `FFTGvecs= 749 RL`, `BndsRnXs` 1-50, `NGsBlkXs= 59 RL`,
   `DmRngeXs` 0, `LongDrXs` (1,1,1), `COLLBands` 3-6, `HXC_Potential= "HARTREE+SEX CVONLY"`, `EXXCut= 0`,
   `HARRLvcs= 339 RL`, `EXXRLvcs= 59 RL`, `CORRLvcs= 59 RL`, `RT_CPU`/`RT_ROLEs` on k. Output folder with the same name,
   `coll-par-cv_3-6B_X59RL-50B_noSM_H339RL_kpar`, so that `coll_hsex` works as the second `-J`. He used yambo 5.3
   (branch phys-rt); find which Lumen executable has the `collisions` runlevel (`yambo_nl` of bug-fixes or `yambo_rt`
   of master) and say which one was used. His em1s on kx8/kx12 (`/work/sangalli/.../kx{8,12}_nb100/NoTr_E100/
   em1s_59RL_50b_noSM`, yambo 5.2-5.3) are NOT reused. Check: the header of the new collisions (bands, RL, kernel) as
   the kx16 one; optional, if cheap (estimate from the kx8/kx12 timings): the kx16 collisions recomputed with Lumen in
   a separate folder vs those of D. Sangalli (max relative difference), to exclude a code difference in the k trend.
2. chi runs on kx8 and kx12, the same as the kx16 CRANKNIC ones: `build_nl_hsex_input(128, dE_eta, 40, I2,
   folder=run_dirs_eta[grid])` with `NLintegrator='CRANKNIC'`, I2 = None (sine) and 1e6 (P&p), ids
   `nl_hsex_id(...).replace('-sin-','-cn-')`, `jobname=[idd, coll_hsex]`, `skip=True`: 4 runs (128 frequencies
   7.85-20.153 eV, step wP/16, damping 0.6 eV, NLtime 40 fs, NLstep 0.01 fs, NL_CPU 4.8, 1 node). New section at the end
   of `YamboNL_Analysis.ipynb`, "HSEX chi on the kx8 and kx12 grids (k convergence)", with the collisions cells and the
   dataset `study_hsex_chi_kgrid`. Cost: kx16 took 8.5-9.5 h per run; with 100 and 294 IBZ points expect ~1.5-2 h
   (kx8) and ~4-5 h (kx12): `all12h` for kx8, `slownodes` for kx12 if the estimate is close to 12 h. At most 3 nodes in
   use with the other jobs.
3. Before launching (report to the user): `du -sh` of the kx16 CRANKNIC run folders (x 4, scaled with the k points) vs
   the home quota (19.5 GB); dry run of `~/tmp_claude/launch_dataset.py` (it must execute the cells that define
   `build_nl_hsex_input`, `nl_hsex_id`, `coll_hsex`, `run_dirs_eta`, `dE_eta`, `code_slow` without the old datasets).
   Launch with the user's go.
4. Checks: every run complete; corrupted frequencies (kx12 had them in IP): first harmonic of the sine vs key (1,0) of
   the P&p (relative difference ~1e-4 expected at 1e6, chi_0 term) and max|P(t)| of each frequency vs the neighbours,
   by frequency group; repair with the restart mechanism if needed. Whatever the outcome, write the note for the
   sysadmin session (clean or corrupted runs, Lumen build of the report, BeeOND, NL_CPU), as in the rule of the
   "Status and open points" section.
5. Analysis: new section of `NL-Chi_Analysis.ipynb` (after the IP k convergence), "k convergence at the HSEX level",
   with `cranknic_correction` and, for each grid, the `Transient_Response` of the CRANKNIC runs built as `chi_hsex()` of
   `Notes/make_figures.py` (no a posteriori broadening; `centrosymmetric=False`, or the keys read from `compute_Xn`, to
   keep chi_(1,+-1)):
   - chi_(1,+-1) on the probe grid: |chi| on the three grids, medians in 10-20 eV and in 11-17 eV, ratios kx8/kx12 and
     kx12/kx16, exponent p of |chi| ~ dk^p (as the IP table); also relative to the third order signal at the pump of
     the runs (ratio R of the quadratic and cubic components, as in IP).
   - chi1 (1 + 4 pi chi1, Im eps): exciton position and height, rel. rms kx8/kx12 vs kx16 in 10-20 eV.
   - chi_0, chi_+, chi_- on the output grid (10.95-17.05 eV): rel. rms and ratio of the maxima kx8/kx12 vs kx16,
     shift of the structures near the exciton; and, if cheap, the transient response (accumulated envelope, pump of
     the RT runs, the 5 delays of Fig. dchi_cuts) kx12 vs kx16.
   - Markdown "Outcome" cell with the numbers; report them to the user (who brings them to the laptop session).
6. Figure: NOT on the cluster. The laptop session writes the data function in `Notes/make_figures.py`, the export in
   `Paper-PumpProbe-NL-Chi/export_data.py` (run on the cluster as in the "Article" section) and the figure (|chi_(1,1)|
   vs the probe energy on the three grids, possibly Im chi_0) in `Paper-PumpProbe-NL-Chi/make_figures.py`.
7. Commit and push the two notebooks from the cluster only with the user's go; in the meantime the laptop session does
   not edit them.

Outcome (2026-12-02, CLI session on the cluster). Collisions with `yambo_nl -e -X s -v h+sex+cvonly` of Lumen `bug-fixes`
(5ec7644; CVONLY must be on the command line, otherwise the regenerated input drops it: first kx8 run without it kept as
`..._allpairs`), jobs 62776-62778, 1 node: kx8 1m16s, kx12 13m, kx16 1h06m (em1s dominates); headers as the kx16 one
(CV only, bands 3-6, 339/59/59 RL, 3 x N_IBZ collisions). kx16 recomputed with Lumen (`coll-lumen-...`) vs D. Sangalli:
max |difference| 2.6e-3 of the max, median relative 6e-4 (no code difference). chi runs (jobs 62814/62818 kx8 all12h
1h44m/1h20m, 62815/62816 kx12 slownodes 4h27m/4h59m; BeeOND, NL_CPU 4.8): all clean (max|P| within 2% of the
neighbours, |chi(1,0)-chi1|/|chi1| <= 4e-5); sysadmin note `~/tmp_claude/sysadmin_note_20261202.md`. Section "k
convergence at the HSEX level" of `NL-Chi_Analysis.ipynb` (after the IP k convergence, with an Outcome cell), numbers
kx8 / kx12 / kx16:
- |chi_(1,+-1)| medians 10-20 eV: (1,1) 0.258/0.080/0.026 au, (1,-1) 0.401/0.109/0.039; ratios kx8/kx12 3.2-3.7
  (p 2.9-3.2), kx12/kx16 2.8-3.1 (p 3.5-3.9); 11-17 eV 3.3-4.4 and 1.9-2.8 (p 3.0-3.7 and 2.3-3.5). As in IP.
- R (quadratic/cubic, 1e6) 46/13/5.7 in 10-20 eV, 37/8.3/2.5 in 11-17 eV; I_eq 2.1e9/1.7e8/3.3e7 (10-20 eV),
  1.4e9/6.9e7/6.2e6 kW/cm^2 (11-17 eV).
- chi1: exciton 12.957/12.906/12.879 eV, height 2.300/2.346/2.359; Im eps rel. rms vs kx16 7.0% / 2.4%.
- chi_0, chi_+, chi_- vs kx16 (11-17 eV, rel. rms / ratio of the maxima / shift near the exciton): kx12 0.14/0.97/-0.024,
  0.14/1.01/-0.031, 0.44/0.93/-0.069 eV; kx8 0.40/0.89/-0.088, 0.57/1.24/-0.108, 0.74/1.16/-0.047 (chi_- differs
  where it is small, above 13.5 eV).
- 4 pi dchi (accumulated, 6e7, 5 delays) vs kx16: kx12 rms 0.11-0.17, maxima 0.95-0.99, shift -0.017..-0.030 eV; kx8
  0.37-0.40, 0.88-0.92, -0.075..-0.097 eV. kx8 not adequate; kx12 -> kx16 mostly a rigid 0.02-0.03 eV shift following
  the exciton.

### Handoff (2026-12-14): HSEX chi at low probe frequencies, transient window from 8.6 eV (for the laptop session)
Goal (user, 2026-12-14): show the RT and chi results from ~8.7 eV instead of 11 eV, to see the replica of the exciton in
chi_- at E_x - 2wP ~ 9.8 eV. chi_-(w) = chi_(1,-2)(w+2wP) and chi_0(w) were already in the 128-frequency runs
(7.85-20.153 eV); only chi_+(w) = chi_(1,2)(w-2wP) needed probe frequencies below 7.85 eV.
DONE on the cluster (section "HSEX chi at low probe frequencies" at the end of `NL_Chi/YamboNL_Analysis.ipynb`, dataset
`study_hsex_chi_low`, with an Outcome cell; `build_nl_hsex_input`/`nl_hsex_id` have a new argument `start`, default
7.85, old ids unchanged): sine and P&p (pump 1e6) HSEX CRANKNIC runs on kx16, kx12, kx8 with 28 probe frequencies
5.525-8.141 eV on the same lattice 7.85 + k wP/16 (24 new, the 4 at 7.85-8.141 eV in common with the 128-frequency
runs). Inputs checked variable by variable against the 128-frequency runs: only `NLEnRange` (5.525-8.2375) and
`NLEnSteps` (28) differ; same job script except the partition (`all12h`). Run folders, in each `kx{8,12,16}_nb100_NoTr_E100`:
`hsex-pulse-E1_1e3-nlenrange_5.525-8.238-nlensteps_28-bands_3-6-damp_0.6-cn-nltime_40` and
`hsex-Pp-Ep_1e3-EP_1e6-PE_1.55-nlenrange_5.525-8.238-nlensteps_28-bands_3-6-damp_0.6-cn-nltime_40`.
All clean (no corrupted frequency; |chi_(1,0)-chi1|/|chi1| <= 1.3e-6); at the 4 common frequencies P(t) equals the
128-frequency runs within 1e-12, chi1 and (1,0) within 1e-13, (1,+-2) within 3e-7.
**Fit window (important):** on the 128-frequency runs the automatic window of `Xn_frequency_mixing` starts at 18.65 fs
at every frequency; on the new runs, indices 0-19 (5.525-7.366 eV), it is cut at the dephasing time (13.2 fs) and the
weak key (1,2) (5-15 au there, max 264 au at 12.6 eV) is jagged by +-20% (free oscillations still present). With
`Xn_frequency_mixing(pp_low, X_order=(1,2), Trange=[18.65, 40.])` (= the window of the 128-frequency runs) it is smooth
on the three grids and unchanged at the common frequencies. Keep the automatic window on the 128-frequency runs (the
numbers already published do not change). The sine runs (`Xn_single_frequency`, X_order 3) need no change. The key
(1,-2) of the new runs is not reliable at 6.203 and ~7.75 eV (pump harmonics), irrelevant: it enters only below 5 eV.
Plan (points 1-3 DONE on the cluster on 2026-12-14 at the user's request, see the Outcome below; the laptop session
makes only the plots and the text):
1. `Notes/make_figures.py`, `chi_hsex(grid, keys)`: read also the low runs (constant like `HSEX_CHI`, e.g.
   `HSEX_CHI_LOW = 'nlenrange_5.525-8.238-nlensteps_28-bands_3-6-damp_0.6-cn-nltime_40'`), compute chi1 (sine) and the
   keys (P&p, `Trange=[18.65, 40.]`) of both run pairs, join them dropping the 4 common frequencies (indices 24-27 of the
   low runs), and build the arrays constructor `O.Transient_Response(freqs_eV, chi1, keys, E0P, wP, centrosymmetric=True)`
   (MPPI `TransientResponse.py`; E0P and wP of the chi runs as `from_Xn` takes them; probe grid 152 frequencies
   5.525-20.153 eV, output grid 8.625-17.05 eV). With keys=True return the joined keys and chi1. Check: in 10.95-17.05 eV
   chi_0, chi_+, chi_- and dchi identical to the current version (same 128-frequency data, same window); the 4 common
   frequencies are a check of the join.
2. Windows of the HSEX figures and numbers (Notes Secs. 3.4-3.5 and the article): 11-17 eV -> ~8.7-17 eV for the chi
   side. Appendix B (k convergence, `hsex_kgrid_data`): the same extension on kx8/kx12 (same `chi_hsex`).
3. RT side: NO new RT runs are needed (checked on the cluster, 2026-12-14). The RT runs of the article (HSEX, kx16,
   bands 3-6, pump 6e7 along +x and -x, the 41 probe times 11-21 fs of `T_PROBES_DENSE`, pump-only and probe-only
   references) have a DELTA probe: there is no frequency range in their input, Delta eps is the Fourier transform of
   P(t) (on disk, IO step 0.005 fs) and `rt_eps`/`rt_even` already return it on 0-689 eV (step 0.103 eV, smoothing
   0.6 eV). Check: max|Im Delta eps| of the even part at tau -2.91/0.09/3.09 fs is 1.3e-4/2.9e-4/8.6e-5 in 8.6-11 eV
   (4.2e-3/3.2e-3/4.8e-4 in 11-17 eV). So the extension is analysis only, with the same parameters and delays: in
   `Notes/make_figures.py` the 11-17 eV window is hard-coded in `hsex_dense_data` (`Em = np.arange(11, 17...)`, the
   printed measures `s = (w >= 11) & (w <= 17)`) and in the other HSEX data functions used by
   `Paper-PumpProbe-NL-Chi/export_data.py` (`rt_setup`, `eq_hsex`, `chi3_hsex`, `dchi_cuts`, `maps`, `line_fit`,
   `fringes`, `kgrid_hsex`): move them to ~8.7-17 eV (lower limit = 8.625 eV of the new chi output grid) together with
   point 1, then run `export_data.py` on ismhpc as usual and redo the figures and the numbers of the text (Notes Secs.
   3.4-3.5, article). The numbers in 11-17 eV must not change. The signal below 11 eV is small (~5-10% of the maximum):
   decide with the user how to show it (e.g. a separate color scale or a zoom on 8.7-11 eV for the replica at ~9.8 eV).
   Note: the HSEX RT of D. Sangalli (bands 3-12, `Davide_data`, ypp `o-abs`, used only in the notes, Fig. maps_hsex)
   starts at 10.0 eV and has no polarization: it cannot go below 10 eV without new runs.

Outcome (2026-12-14, CLI session on the cluster; user's request: analysis and data on the cluster, plots on the laptop,
as for the other figures). `Notes/make_figures.py`:
- `chi_hsex(grid, keys, low=True)`: joins the low runs (`HSEX_CHI_LOW`, fit window `HSEX_LOW_TRANGE = [18.65, 40.]`,
  the `HSEX_LOW_COMMON = 4` common frequencies checked, max deviation 3-6e-9 of the max, and dropped) to the 128-frequency
  runs: 152 probe frequencies 5.525-20.153 eV, output grid 8.625-17.053 eV (88 points); arrays constructor of
  `Transient_Response` (centrosymmetric). `low=False` gives the old version exactly; it is used by `hsex_ac_data` and
  `fig_dc_hsex` (RT of D. Sangalli from 10 eV, notes figures unchanged). Same on kx8/kx12 (`hsex_kgrid_data`).
- `HSEX_WINDOW = (8.7, 17.)` (maps grid `Em`, 0.02 eV) and `HSEX_WINDOWS = [(11, 17), (8.7, 17), (8.7, 11)]` (the
  printed measures of `hsex_dense_data` in each window). `fringes_data` prints the extrema of |a| on the whole grid.
- Checks: chi_0, chi_+, chi_- and dchi (probe time) identical to the old ones on 10.95-17.05 eV; differences only at the
  first point of the old grid (10.95 eV), where `cranknic_correction` (interpolation at w_eff < w) extrapolated before
  (now it has the data below): up to 1.8e-2 of the max of chi_- at that point only; accumulated envelope (transform on
  the longer probe grid) 1e-3 in 11-17 eV (5e-3 at the edges). All the printed numbers in 11-17 eV unchanged at the
  printed precision (e.g. maps accumulated 0.04/1.00, tau > 1.5 0.09/1.10 (Delta eps) 0.09/1.09 (Im); AC 0.19/1.00; 2wP
  |a| chi/RT 0.95-1.08, phase 0.085 rad; line fit E_x 12.859, Gamma 0.567 eV, dE 0.6, dGamma 2.3 meV).
- New numbers, 8.7-11 eV (RT even part vs chi, Delta Im eps, rel. difference / ratio of the maxima chi/RT): accumulated
  all 0.13/1.07, tau < -1.5 0.15/0.96, |tau| < 1.5 0.10/1.07, tau > 1.5 0.18/1.00; probe time 0.29/1.11 (0.35/0.84,
  0.19/1.11, 0.44/1.13). There the AC part dominates (chi map: norm DC/full 0.44, AC/full 0.90, max|AC|/max|DC| 1.40):
  2wP component where |a| > max/2 of the window (9.21-10.95 eV): |a| chi/RT 0.98-1.08 (median 1.05), phase within 0.089
  rad; AC power centroid RT -0.87 fs, chi accumulated -0.55 fs. |a| has a maximum at 9.98 eV (0.221e-3; 0.827e-3 at
  12.50 eV) = replica of the exciton in chi_- (E_x - 2wP = 9.79 eV), minimum at 11.34 eV. Signal: max|Delta Im eps| of
  the maps 3.0e-4 below 11 eV vs 4.9e-3 in 11-17 eV (6%).
- Data: `export_data.py` (unchanged) run to `~/tmp_claude/paper_data_ext` and copied to `Paper-PumpProbe-NL-Chi/Data`
  (committed from the cluster this time). Extended: `chi3_hsex`, `dchi_cuts` (chi), `fringes`, `line_fit`, `maps`
  (`w` 8.625-17.05, `Em` 8.7-17.0), `eq_hsex` and `kgrid_hsex` (`freqs` from 5.525 eV). The RT spectra are there in the
  extended range: `maps['rt']` on `Em` 8.7-17 and `maps['rt_w']` on `w` (41 delays), `dchi_cuts['rt_even']` and
  `eq_hsex['eps_rt']` on `E` 0-689 eV (unchanged files: RT side identical, `rt_setup.npz` not rewritten).
- To do on the laptop (`Paper-PumpProbe-NL-Chi/make_figures.py`, plots only): `fig_dchi_cuts(erange=(11, 17))` ->
  (8.7, 17); `fig_maps`/`fig_dcac_maps` follow `Em`, `fig_chi3_hsex` and the w axes follow `w[0]` (automatic): check the
  color scales (signal below 11 eV ~6% of the maximum: decide with the user, e.g. a zoom or a separate scale on
  8.7-11 eV for the replica at ~9.8 eV), the inset of `fig_kgrid_hsex` (`ins.set_xlim(7, 18)`), the vertical line at
  E_x - 2wP; then the text (article, and the notes Secs. 3.4-3.5 if wanted: their figures are made on the cluster by
  `Notes/make_figures.py`, still 11-17 eV in `fig_dchi_rt(level='hsex')`, `fig_chi3`).
DONE (2026-12-15, laptop session): article figures and text extended (Fig. chi3_hsex Re and Im, x10 below 11 eV only in
the two maps of Fig. maps, right panel of Fig. maps = average over the delays; Fig. dcac_maps lines at E_x, E_x +- 2wP).
Notes: `chi3_hsex`, `dchi_rt_hsex`, `dchi_rt_hsex_6e9` extended to 8.7-17 eV (`HSEX_WINDOW`; measures also in 8.7-17
and 8.7-11 eV, those in 11-17 eV unchanged), text of Sec. 3.4 updated; Sec. 3.5 (RT 3-12 from 10 eV) stays 11-17 eV.
New numbers in 8.7-11 eV: 6e7 accumulated rel. 0.03-0.16 / ratio 0.89-1.06, probe time 0.13-0.40; 6e9 chi vs RT rel.
0.16-0.26 / ratio 0.95-1.17 (vs 1.26-1.58 in 11-17 eV: orders above the third weaker below the exciton).

## Cluster ismhpc
- Reached from the laptop with `ssh -o BatchMode=yes -o ClearAllForwardings=yes ismhpc '...'` (host in
  `~/.ssh/config`, jump through `narro`; ClearAllForwardings avoids the LocalForward 4444 clash). CentOS 7 /
  glibc 2.17: VS Code Remote-SSH does not work. The connection sometimes times out: just retry later.
- Never run heavy computations on the login node `frontend`: use slurm. At most three nodes in use at the same time (cluster rule,
  2026-10-13): MPPI datasets of 1-node runs with `num_tasks` <= 3, counting the other running jobs. Always use the partition `all12h` (32 cores
  per node), also for the short test/diagnostic runs: it runs on all the nodes and gives no problems (user's choice,
  2026-10-06; the `debug` partition is not used). Runs longer than 12 h (e.g. the kx16 yambo_nl runs on one node,
  ~14 h) use `slownodes` (time limit 2 days, wnode01-02, 04-05, 07-08): `yambo_nl_code(nodes, partition)` in the first
  cell of `YamboNL_Analysis.ipynb`. Home quota 19.5 GB (11 GB used on 2026-10-05: watch the size of new runs,
  BeeOND scratch is used for the runs).
- Python: `~/miniconda3` base, python 3.13; numpy, scipy, matplotlib, netCDF4 and the Jupyter stack are pip-installed
  (update with pip). Notebooks are executed in place with
  `jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.kernel_name=python3 --NotebookClient.record_timing=False <nb>.ipynb`
  The user also works interactively: the LocalForward 4444 of the ssh config is the tunnel used to run a Jupyter server
  on the cluster and open the notebooks in the browser of the laptop.
- MPPI is installed in editable mode from `~/Applications/MPPI` (branch master): `git pull` there to get the latest
  version (laptop copy: `D:\Projects\Research\MPPI`, python `C:/Users/Marco/miniconda3/python.exe`).
- QE and Yambo need different environments (pw.x: Intel MPI + MKL; yambo: OpenMPI), loaded by the module files
  `~/module_script/qe_module` and `~/module_script/yambo_module`, passed to MPPI as `RunRules(pre_processing=...)`
  (included in the slurm scripts, sourced before direct runs, output discarded). Without them pw.x fails with
  `libmkl_gf_lp64.so: cannot open shared object file`. `code.show_environment()` prints the modules and executable.
  `export OMPI_MCA_btl=^openib` (in .bashrc and yambo_module) only hides a harmless OpenFabrics warning.
- Production RunRules (always `partition='all12h', memory='125000'` and BeeOND):
  - QE: `time='11:59:00', ntasks_per_node=16, cpus_per_task=2, omp_num_threads=2,
    pre_processing='/home/dalessandro/module_script/qe_module'`, `QeCalculator(rr, activate_BeeOND=True)`
  - Yambo: `ntasks_per_node=32, cpus_per_task=1, omp_num_threads=1,
    pre_processing='/home/dalessandro/module_script/yambo_module'`,
    `YamboCalculator(rr, executable='yambo_nl', activate_BeeOND=True)` (or `yambo_rt`, `ypp`, `yambo`)
- Claude submits slurm jobs only when the user asks explicitly, or for repairs/tests agreed with the user (user's rule,
  2026-10-09); otherwise the user runs the notebooks that launch them from Jupyter. Jobs of the production notebook are
  launched without Jupyter with `~/tmp_claude/launch_dataset.py` (see the Handoff section). The analysis notebooks
  (e.g. `NL-Chi_Analysis.ipynb`) Claude may execute directly on the login node:
  `nohup jupyter nbconvert ... --execute --inplace ... > ~/tmp_claude/<nb>.log 2>&1 &`.
- Claude can run either on the laptop (desktop app; cluster commands through
  `ssh -o BatchMode=yes -o ClearAllForwardings=yes -o ConnectTimeout=30 ismhpc`, allowed in `.claude/settings.local.json`)
  or directly on the cluster (Claude Code CLI in the conda env `tools`, inside `tmux new -s lif`, started in `~/work/LiF`,
  Remote Control on): there the commands are local (no ssh prefix) and long monitoring survives the laptop.
- Ask the user before launching p2y/yambo/yambo_nl runs (cost, quota). The user prefers clean runs from scratch to
  reusing old outputs, unless stated otherwise.

## QuantumESPRESSO and Yambo: things learned
- QE 7.0 (`pw.x`). Yambo: the Lumen 2.1.0 fork, rebuilt on 2026-10-01 in `~/Applications/Lumen` (core, nl-project,
  rt-project; executables yambo, ypp, yambo_nl, yambo_rt, p2y in `gpl-gcc_10.2/bin`). **Since 2026-10-23 the
  default in the PATH (`~/.bashrc`) is the Lumen `bug-fixes` branch** (commit 5ec7644, build
  `~/Applications/Lumen/bug-fixes-gcc_10.2`): `yambo`, `yambo_nl`, `ypp`, `ypp_nl`, `p2y`, `a2y` come from it;
  `yambo_rt`, `ypp_rt` (not built there) still from the master build. Differences: Berry phase polarization with
  forced periodicity (string phase mod pi, `Berry_polarization_EQ.F`; the input flag `FrNoPerP` that should
  disable it is never read in that branch) and 112 other commits, so new results may not be bit-identical to
  the master runs. Shells, tmux panes and Jupyter kernels opened before must be restarted (or `source ~/.bashrc`)
  to pick up the new PATH; jobs inherit the PATH of the shell that submits them. Details in `~/sysadmin/CLAUDE.md`.
- The nscf used for p2y must use `force_symmorphic=True` (default of MPPI PwInput >= 1.3): with non-symmorphic
  symmetries this yambo silently activates no runlevel (inputs with only setup variables, report named `r-..._ypp`).
- p2y always ends with MPI_ABORT after writing the wavefunctions, but the SAVE is fine.
- MPPI YamboInput: keep `reformat=True` (yambo regenerates the input with the `-V` verbosity of args, dropping the
  other variables). Units are set with `set_array_variables(units=...)` (eV, fs, kWLm2, ...).
- ypp bands: use `BANDS_kpts` (not `BANDS_path` labels) and `INTERP_mode='BOLTZ'` (NN gives step-like bands).
- yambo_nl: the DELTA field is written as a single time step of value E0/dt (so int E dt = E0); SIN/SOFTSIN fields start
  at `FieldX_Tstart`; the transient after the switch on decays with the dephasing (NL_damping).
- yambo field intensities (`FieldX_Int`, input unit `kWLm2`, reports `[kWCMm2]`) are in kW/cm^2: E0 = sqrt(4 pi I/c) au
  with I in au (AU2KWCMm2 = 6.4364086e12), 1e6 -> 1.194e-4 au. The "kW/m^2" written in these notes and in the notebooks
  for the yambo_nl runs are kW/cm^2. Davide's RT pump is 6e9 kW/cm^2 (E0 = 9.25e-3 au, 6000 times our 1e6 pump).
- yambo vector alat of a fcc cell is alat/2 (YamboDftParser `rescale=True` lattice differs by 2 from PwParser).
- SAVEs made with older yambo versions: the setup databases (`ndb.gops`, `ndb.kindx`, `ndb.kpts`) written by yambo 5.2
  give NaN overlaps (`ndb.Overlap` DIP_S, `ndb.dipoles` DIP_iR) and a NaN Berry polarization at t=0 with Lumen 2.1.0
  ("Found NaN in carr. Dynamics stopped"): remove them and redo the setup (`yambo` without arguments in the run folder).
- yambo_nl INVINT integrator (default): Cayley step with the Hamiltonian at the beginning of the step. For the static
  part a transition energy E evolves as E_eff = (2hbar/dt) arctan(E dt/2hbar): dt = 0.05 fs red shifts the 10-20 eV
  spectrum by ~2 eV (17.4 -> 15.4 eV), dt = 0.01 fs by ~0.1 eV; the field acts with a delay dt/2 (phase w dt/2, also
  the delta kick). CRANKNIC (midpoint Hamiltonian, 2x cost) has the same static phase error. Use NLstep = 0.01 fs.
- yambo truncates the job string (-J) at 100 characters: keep the run ids of MPPI datasets within 100 characters.
- yambo_nl INVINT with the SEX kernel (HARTREE+SEX): spurious broadening of the exciton proportional to NLstep
  (+0.39 eV at 0.01 fs): use CRANKNIC (0.01 fs, energy map only, no dt/2 field delay; `cranknic_correction` of
  `Dchi-neq_Analysis.ipynb`) for the HSEX runs. In IP INVINT 0.01 fs is fine.
- `UseDipoles` (fixed dipoles instead of the Berry coupling) gives only the linear response correctly.

## MPPI for the analysis (user side)
- Parsers: `YamboNLDBParser(<run>/ndb.Nonlinear)` reads the yambo_nl database and its fragments (attributes
  `IO_TIME_points`, `Polarization` [one (3,nt) array per run], `E_ext`, `Efield`, `Efield_general`, `n_runs`,
  `NL_damping`, `get_time()`); `YamboOutputParser.from_file(o-file)` reads o- files (also `NL_pol_F1` and the
  `YPP-eps_along_E` spectra, columns `col1`, `col2`, ...).
- Optics: `Linear_Response(time, pol, efield, eta=...)` (delta field: eps = 1 + 4 pi P(w)/E(w));
  `Xn_single_frequency(data, X_order=n)` (one SIN field per run); `Xn_frequency_mixing(data, X_order=(n_probe,
  n_pump))` (probe = field 1 varying with the run, pump = field 2 fixed). Methods `check_harmonic_reliability`,
  `eval_Pw`, `eval_Ew`, `compute_Xn(set_units_of_measure=False)`. chi in atomic units (P = chi E), esu with
  `set_units_of_measure=True`.
- Conventions of MPPI >= 1.3 (changed on 2026-10-02, see the MPPI notes and Boyd ch. 1):
  - negative orders use the conjugate field: the keys (1,-1), (1,-2) changed in sign/phase w.r.t. the results computed
    with MPPI < 1.3 (and differ from YamboPy, which does not conjugate);
  - the chi include the degeneracy factor D (see above); the zero-th order of `Xn_single_frequency` is divided by |E|^2;
  - `Linear_Response` now multiplies the FFT by dt (before: factor 2, eps-1 changes by dt/2, ~3% for the 0.05 fs IO step);
  - dephasing threshold 12/damp in both Xn classes (6/damp gave ~3% errors on the third order keys);
  - all the harmonics with a sizeable amplitude must be in the fit (e.g. the third harmonic of the pump, X_order=(1,3)),
    otherwise they spoil the weak terms; if the estimated time window is longer than the simulation the fit starts at
    the dephasing time with a warning.
  - Every result of the LiF notebooks computed before these changes must be recomputed.
- MPPI >= a7aac3f (2026-10-07, review of the Optics classes driven by LiF, see the MPPI CLAUDE.md):
  - `compute_Xn(..., broadening=None, renormalize=True)` of both Xn classes and `O.Utils.lorentzian_broadening(freqs,
    chi, delta)`: a posteriori Lorentzian broadening (eV) of the keys linear in the probe (key 1 of the sine, keys (1,m)
    of the mixing; the others are returned unchanged). Use it instead of the prototype in the notebook.
  - the harmonic fits are stored per frequency (eval_Pw/eval_Ew/compute_Xn no longer repeat them: LiF 201 frequencies
    13 s -> 2 s, identical results); the fit window of the mixing never starts before the dephasing time (no LiF
    frequency was affected); the time sampling warnings are now one summary line (the old ones on LiF were spurious).
  - `generate_frequencies` drops a key whose frequency coincides with another one (e.g. (1,-3) when w = 6 wP).
  - INVINT phase: the fields act with a delay dt/2 (phase w dt/2 = 0.13 rad at 17 eV with NLstep 0.01 fs), the same for
    the delta and the sine/P&p runs, so it cancels in the internal comparisons. It can be removed by adding dt/2 to the
    `initial_time` of the fields (`efield['initial_time']` for `Linear_Response`, and consistently for the Xn classes);
    to be done for the comparison with the RT runs of Davide (dt = 3 as, negligible delay).
- MPPI >= f0f8add (2026-10-20): `O.Transient_Response` (transient response dchi from the chi, monochromatic pump,
  envelope at the probe time, accumulated envelope; see the handoff of 2026-10-20 above), `O.Utils.time_weighted`,
  `AnharmonicOscillator.delta_probe_response` (exact P_Pp - P_P of the oscillator for a delta probe with any pump).
- MPPI tutorials useful as reference: `Analysis_Optics.ipynb` and `Model_AnharmonicOscillator.ipynb` (classical
  anharmonic oscillator with analytical chi: the Optics module reproduces chi1, chi2, chi3 and the mixing keys to
  1e-6-1e-3), `Tutorial_YamboNLDBParser.ipynb`. `mppi.Models.AnharmonicOscillator` can be used to test any new analysis
  formula (e.g. dchi^neq) against exact results before applying it to LiF.

## Status and open points (2026-10-06)
Results so far (details and comments in `NL-Chi_Analysis.ipynb`):
- chi1 from delta, sine and P&p (1,0) agree (kx8: 2.7% delta vs sine after fixing NLstep and the setup). The third
  order term is `(chi(1,0) - chi1)/(EP**2/4)` (EP = `Efield2[0]['amplitude']`, E0 in au), checked also against the
  pump intensity scaling.
- chi(1,+-1) is NOT zero although LiF is centrosymmetric: |chi(1,+-1)||E_P|/|chi1| ~ 1e-3-1e-2, 10 times the third
  order term, resonant with the probe. Excluded: harmonic fit (X_order (1,3), raw spectrum of P(t)), k sampling of the
  ground state (k/-k closure, E and dipoles), nonlinearity/noise (exact E_p*E_P scaling), time integrator (CRANKNIC).
  Remaining candidate: discretization of the Berry coupling in k. The kx12 test (5 frequencies) was inconclusive
  because chi1 itself is not k converged there.
- k convergence of chi1 (delta runs): with damping/broadening 0.1 eV no grid is converged above the gap (kx8 vs kx16
  19% mean, kx12 vs kx16 11%); with 0.3 eV kx12 is converged within 2% (kx8 6%, artifact peak at 17.5 eV); with
  0.6 eV also kx8 (2.6%).
- A posteriori broadening of chi1 and of the keys (1,m) (linear in the probe): Lorentzian convolution on the probe
  grid = chi(w + i Delta); validated on the oscillator (~3%, limited by the window tails) and on LiF (sine broadened by
  0.2 eV vs delta with eta 0.3 eV: 3%); reliable up to Delta ~ 0.3 eV in a 10-20 eV window. Not the same as a larger
  dynamical damping (the pump-only denominators are not broadened), but analogous to Davide's smoothing (he uses
  dephasing 0 in the dynamics and sm 0.6 eV in post-processing).
### GOAL OF THE CURRENT PHASE (2026-10-07)
Understand why the chi2 terms chi(1,+-1), which must vanish in centrosymmetric LiF, are dominant w.r.t. the chi3 terms
((1,0)-chi1 and (1,+-2)). Every analysis of this phase must be oriented to this question; the comparison with Davide
(transient absorption, eval_dchi_neq) is postponed. Results with damping 0.3 eV (final runs, 2026-10-08, 10-20 eV, all
frequencies): quadratic/cubic ratio (median) 22 on kx8 and 9 on kx12 (vs (1,+-2): 40 and 15); |chi(1,+-1)||E_P|/|chi1|
max 2.8e-3 -> 1.3e-3 and median 3e-4/2e-4 -> 1.5e-4/1.2e-4 from kx8 to kx12 (factor ~2, close to (12/8)^2 = 2.25),
while the cubic terms change little (max |chi(1,0)-chi1|/|chi1| 1.1e-4 -> 8.6e-5, median (1,+-2) unchanged): chi2
decreases with the k grid, the cubic terms do not. The chi(1,+-1) of the two grids have different shapes (mean rel.
diff 40-60%). Single field SHG |chi_2||E_p|/chi1 < 3e-6: per unit field and without the degeneracy factor (chi(1,+-1) = 2 chi2) the
probe SHG chi2 is ~5-7 times smaller than the mixing chi2 (medians, different frequency arguments).

Analyses to implement in `NL-Chi_Analysis.ipynb` (new part) when the single-node runs are available:
a. Revision of the new part on the 1-node runs (same names as before); replace the broadening prototype of the old
   part with `compute_Xn(broadening=...)` of MPPI.
b. 1-node vs 2-node runs (`..._2nodes`, `..._corrupted` folders): are the "good" 2-node runs identical to the 1-node
   ones? (relative differences of all the keys, in particular chi(1,+-1)).
c. Signal to noise map: for each frequency and key, residual of the harmonic fit (rms of P(t) - fitted signal in the
   fit window, from the stored fits of `Xn_frequency_mixing`/`eval_Pw`, see `perform_harmonic_analysis`, results dict
   + B0 + residual) vs the amplitude of the components (1,0), (1,+-1), (1,+-2) and of the difference (1,0)-chi1
   (difference of two runs: estimate its noise from the residuals of both). Flag the frequencies where a key is not
   above the noise.
d. Intensity scan (runs `study_scan` of `YamboNL_Analysis.ipynb`, kx8, damping 0.3 eV, 39 frequencies = every 4th of
   the 155 grid, step wP/4: pump 2.5e5 and 4e6 kW/m^2, probe 4e3 kW/m^2; reference = the 1-node kx8 P&p run at the
   same frequencies, indices 0,4,...,152): exponents a (probe) and b (pump) of |P(key)| for each key and frequency
   (expected a=1 and b=0,1,2 for (1,0),(1,+-1),(1,+-2)); stability of the normalized chi between the intensities
   (criterion: <~1% and exponents within ~0.01); third order (1,0)-chi1 from different intensity pairs. Purpose: check
   that the extracted chi are not affected by noise (low field) or higher orders (high field) and whether a larger
   pump can be used to improve the S/N of the cubic terms.
e. Trend of the chi2/chi3 ratio with the k grid (kx8 vs kx12, possibly kx16): the main hypothesis for the chi2 terms is
   the k discretization of the Berry coupling in the dynamics with two fields.
Done (2026-10-08): b (kx8 1 node = 2 nodes bit by bit) and d (section "Intensity scan (kx8)" of the notebook, with
conclusions). Outcome: chi(1,+-1) is exactly bilinear (a = b = 1.000, normalized chi stable to ~1e-3 over x16 pump and
x4 probe intensity): a genuine second order response of the discretized dynamics, ~Dk^2 (kx8 -> kx12). Its
dominance is a statement on the signals at our pump field, not on the chi: the quadratic component grows as E_P and the
cubic one as E_P^2, so with fixed chi the ratio R ~ 1/E_P (median 41.5, 21.2, 10.6 at 2.5e5, 1e6, 4e6 kW/m^2), with no
breakdown of perturbation theory (that would show up as chi changing with the field). The intrinsic quantity is the
crossover intensity: cubic signal larger above I_eq = I_P R^2 = 4.7e8 (kx8), 7.3e7 (kx12) kW/m^2 (median 10-20 eV; RT pump 1e8). Third
order: (1,+-2) stable (b = 2.00); (1,0)-chi1 limited by a floor ~1e-6 chi1 on (1,0) (20% error at pump/4, 1% between
1e6 and 4e6). Next runs: pump >~4e6 kW/m^2 (still perturbative) and kx12/kx16; chi(1,+-1) to be dropped in dchi^neq
(zero by symmetry) but it measures the k discretization error (the cubic keys differ 35-50% between kx8 and kx12).
Still open: c (S/N map from the fit residuals, partly superseded by the scan) and e on kx16.
Broadening 0.5 eV (2026-10-08: 0.3 eV damping + `compute_Xn(broadening=0.2)`, shown side by side with 0.3 eV in the
notebook): chi1 and the cubic keys get closer between kx8 and kx12 (chi1 4.8% -> 2.3% mean; chi(1,1,-1) 48% -> 35%,
ratio of the maxima 1.67 -> 1.24; delta kx12 vs kx16 0.8%), while chi(1,+-1) does not (ratio of the maxima kx8/kx12
3.5-4.2 -> 3.3-3.6, mean difference 60-90%) and R does not decrease (median 22 -> 29 kx8, 8.5 -> 8.9 kx12; I_eq
8.6e8 / 7.8e7 kW/m^2). So chi(1,+-1) is not a slowly converging spectral sum but a k discretization error of the
coupling (Berry finite differences), R ~ Dk^(2-3) / E_P: only a finer k grid and a stronger pump reduce it.

Next:
1. Run the damping 0.3 eV sine and P&p runs (kx8 and kx12, 10-25 eV, 155 frequencies with step wP/16, NLtime 100 fs)
   and revise the whole `NL-Chi_Analysis.ipynb` on them (chi extraction, chi(1,+-1) relative size, third order).
2. `eval_dchi_neq(omega, omega_P, tau, EP, x11, x1m1, x11m1, x12, x1m2)`: check it against the formula above (shifted
   grids, now exact with the step wP/16; complex pump amplitude i*EP/2 instead of the real EP; phases exp(+-i wP t0P)
   and the delay convention; E_p(w')/E_p(w) ratios of the probe used in the RT runs). Test it on the oscillator.
3. Done in MPPI (a7aac3f): use `compute_Xn(broadening=...)` in the notebook instead of the prototype. Before the
   comparison with Davide, remove the INVINT phase w dt/2 consistently from all the chi (see the MPPI section).
5. The damping 0.3 eV runs are being repeated on a single node (2026-10-07): the 2-node runs showed MXM segmentation
   faults (hundreds of 400 MB core dumps, deleted) and the kx12 sine run had 36 wrong frequencies. The 2-node runs
   are kept with the suffixes `_2nodes` / `_corrupted` for comparison. Use 1 node for yambo_nl until the inter-node
   communication is understood.
   Outcome (2026-10-08): the kx8 1-node runs are bitwise identical to the 2-node ones; the kx12 1-node sine is good,
   but the kx12 1-node P&p (wnode07) is corrupted at 37 frequencies (indices 10,14,...,154, |P| 76-89% of the right
   value, no error message), while the 2-node kx12 P&p (wnode02,05) is good at all the frequencies (identical to the
   1-node one elsewhere, (1,0) consistent with the sine and the delta). So the kx12 P&p used is the 2-node run, renamed
   to the original name; the 1-node one is kept as `..._corrupted`. Both corrupted runs ran on wnode07 (the kx8 2-node
   P&p on wnode02,07 is fine): suspected faulty node, intermittent and silent. wnode07 is excluded from all the
   yambo_nl jobs (`exclude_nodes = 'wnode07'` in the RunRules cell of `YamboNL_Analysis.ipynb`, passed as
   `RunRules(..., exclude=exclude_nodes)` to rr, rr_debug and rr_2nodes; option of MPPI >= 1e65f4c) and a new run is
   always checked against an independent one (sine vs (1,0), delta).
   UPDATE (2026-10-08): the kx12 pump test run with 1.6e7 kW/m^2 (39 frequencies, wnode02, NL_CPU 4.8) has the same
   corruption: indices 10,14,...,38 (|P| ~80%), i.e. the same frequency group (indices 2 mod 4) from its third
   frequency, as the corrupted kx12 1-node P&p (indices 10,14,...,154); the 2-node kx12 sine had two groups (1,2 mod 8)
   from their third frequency. So it is NOT a faulty node but an intermittent yambo_nl problem, so far only on kx12,
   always starting at the third frequency of a group. The wnode07 exclusion is harmless but not the fix: check every run
   (|chi(1,0)-chi1|/|chi1| > 1e-2 flags the corrupted frequencies, or the pattern of max|P| vs the neighbours).
   2026-10-09: the kx16 sine (groups 1 and 2 from indices 9 and 10) and P&p (group 1 from 9, group 2 from 50) runs are
   also corrupted; the delta run of the same grid is the arbiter (exact below the gap). Restart tests on the kx12 1.6e7
   run (section "Restart of the corrupted frequencies" of `YamboNL_Analysis.ipynb`): recomputing the 8 corrupted
   frequencies with the same NL_CPU 4.8 (same group) gives correct values, and NL_CPU 1.32 gives fragments identical bit
   by bit: the error is random/intermittent, correct runs are exactly reproducible. NL_CPU 1.32 (32 tasks on k) is ~2.5x
   slower than 4.8. Repair: yambo_nl recomputes only the frequencies whose `ndb.Nonlinear_fragment_<index+1>` is missing
   (`NL_start_and_restart`, "RESTART, remaining frequencies"): rename the corrupted fragments, back up job out/report/LOG,
   rerun the same input with `skip=False, clean_restart=False, activate_BeeOND=False` (with BeeOND MPPI copies the job
   folder content in the scratch root while yambo looks in <scratch>/<jobname>, so the fragments would not be found).
   Helpers `backup_run_files`, `remove_fragments`, `missing_fragments` in the notebook; launcher script
   `~/tmp_claude/launch_dataset.py <dataset> [--prepare "<first line of a '# restart preparation' cell>"] [--dry]`.
   kx16 repair launched 2026-10-09 (jobs 59071/59072, slownodes, NL_CPU 4.8). A report for the yambo developers is to
   be written in a dedicated notebook.
   2026-10-20: the investigation of the origin (source analysis, test runs) is carried on by the "Cluster admin"
   session (`~/sysadmin/CLAUDE.md`, section "Open issue: yambo_nl silently corrupted frequencies": all the cases A-H,
   the clean runs, the plan of the tests); this session keeps the repairs of the LiF runs and
   `YamboNL_Corrupted_Frequencies.ipynb`, and brings here the outcome reported there.
   2026-10-22, outcome of the sysadmin tests (details in `~/sysadmin/CLAUDE.md`, "Reproducer 1-4"): 15 test runs
   with short `-J`/`-C` names and no BeeOND (input of case C, also exact) all clean; 4 exact replicas of the
   production MPPI job script of case C (BeeOND `-O`, long names) gave 1 corrupted run, exactly like case C (group 2
   from index 10, c 0.64). Suspects: the long `-J`/`-C` names and/or the BeeOND `-O` directory (not separated yet);
   the source analysis found no state carried across frequencies. The investigation is paused (no instrumented
   build for now). **For this session: whenever a yambo_nl run of the project turns out corrupted, tell the user
   and write a note for the sysadmin session** (the user carries it there, where the occurrences are collected in
   "New occurrences"), with: date, job ID, node, run folder; grid, run type (sine / P&p, pump intensity),
   `NLEnSteps`, `NLtime`, `NL_CPU`, nodes; BeeOND (`activate_BeeOND`, `-O`) yes/no and the `-J`/`-C` names; fresh
   run or restart (frequencies per group to compute); corrupted groups, first wrong 0-based index and its position
   in the group, all wrong indices, c and max|P| ratio; anything unusual in the job output or LOG. Report also the
   clean runs with the same setup (frequency loop, 1 node, `NL_CPU` 4.8, >2 frequencies per group) with BeeOND
   yes/no: the statistics need them. Keep the wrong fragments (`_corrupted*`) and the job outputs as usual.
   Since 2026-10-23 the runs use the Lumen `bug-fixes` build (see "QuantumESPRESSO and Yambo"): say for every
   reported run which build ran it (the header of the report `r-*` says `Branch is master` or `Branch is bug-fixes`).
   **CLOSED (user, 2026-12-14):** the six low-frequency HSEX chi runs of 2026-12-14 were clean, so the problem is
   considered solved: no more notes for the sysadmin session. Keep checking every new yambo_nl run (max|P| vs the
   neighbours, sine vs (1,0)) and tell the user only if a corruption appears again.
4. Decide whether to move the old MPPI Analysis_Optics (LiF version) here.

## Outcome of the handoff (2026-10-10, CLI session on the cluster)
- kx16 repairs done: P&p 64/64 (job 59072), sine 70/70 in chunks (index 154 flagged at 0.976 only because the health
  reference at the grid edge is the constant value of index 152: recomputed twice bit-identical, restored by hand,
  copies `_good_chunk*`). Full check: kx16 sine vs delta mean 1.4% (as kx12), P&p (1,0) vs sine max 4e-5, no
  corrupted frequency. Steps 1-3 of the handoff below are done; step 4 (commit) is pending (user's go).
- `NL-Chi_Analysis.ipynb` executed with kx16 and the pump tests (conclusions cell rewritten). Results (10-20 eV,
  medians): chi(1,+-1) decrease kx12 -> kx16 by 2.6-3.6 (|chi| ~ dk^p, p = 3.4-4.5; kx8 -> kx12 p = 1.0-2.9), single
  field SHG too: k discretization error, drop them. R = 21.7/8.5/5.2 (0.3 eV) on kx8/kx12/kx16, I_eq kx16 2-2.7e7
  kW/m^2 (cubic ~2x quadratic at the RT pump 1e8). Cubic keys: size stable (p ~ 0) but NOT converged in shape in
  16-21 eV (kx12 vs kx16 29-46% of the max, maxima ratio 1.4-2.1; chi1 converged at 1-2%). Pump 4e6 perturbative,
  1.6e7 not (fifth order, changes x5). Open: k convergence of the cubic terms (kx20/kx24 or 0.6 eV total broadening).
- `NL-Chi_Analysis.ipynb` simplified (2026-10-12, user's request, script `~/tmp_claude/simplify_nlchi.py`): no damping
  0.1 eV in the new part, kx8 only in the delta section (eta 0.3/0.5, shows kx8 is not adequate), non-linear terms
  plotted with 0.5 eV on kx12/kx16 (table with p from the kx12/kx16 medians), the kx8 intensity scan and the "dependence
  on the k grid" section removed, one kx12 pump test section (exponent b 1e6->4e6 on 155 frequencies, changes at 1.6e7).
  Then the "Previous analysis" part was removed and the transient absorption part moved to `Dchi-neq_Analysis.ipynb`.
- Cleanup of the runs (2026-10-12, user's request, `~/tmp_claude/cleanup_runs.sh`): see the list in the NL_Chi data
  section; `YamboNL_Analysis.ipynb` (sections of the deleted runs removed, script `~/tmp_claude/clean_yambonl_nb.py`)
  and `YamboNL_Corrupted_Frequencies.ipynb` (case A dropped from the computation, kept as text) updated and checked.
- `YamboNL_Corrupted_Frequencies.ipynb` executed on the final data (cases A-F; 9 of 10 corrupted groups start at the
  3rd frequency of the group; a corrupted group never recovers).

## Handoff (2026-10-09, from the laptop session to the Claude CLI session on the cluster)
The laptop session ("NL-CHI") hands the work over to a Claude CLI session on the cluster (`tmux` session `lif`,
started in `~/work/LiF`). State at 18:20 of 2026-10-09:

Running (independent of any Claude session; check with `squeue -u $USER` and the logs):
- **kx16 P&p repair**, job 59072 (slownodes, wnode01, NL_CPU 4.8, no BeeOND): recomputes 64 corrupted frequencies
  (group 1 indices 9..153 and group 2 indices 50..154) of
  `kx16_nb100_NoTr_E100/Pp-Ep_1e3-EP_1e6-PE_1.55-nlenrange_10.0-25.016-nlensteps_155-bands_3-6-damp_0.3-sin-nltime_100`.
  22/64 done at 18:20, all correct; ~5 h left. Its launcher process was killed (only the slurm job runs): nothing
  to do at the end but the checks below. Health: `python ~/tmp_claude/check_repair_progress.py Pp` (new/ref of max|P|
  w.r.t. the good groups 0 and 3, `*` if off by more than 2%).
- **kx16 sine chunk repair**: driver on the login node (`launch_dataset.py none --exec "# chunk repair: kx16 sine"`,
  log `~/tmp_claude/chunk_repair_kx16_sine.log`, one line per chunk with the health ratio of each frequency) that
  recomputes the 70 remaining corrupted frequencies of
  `kx16_nb100_NoTr_E100/pulse-E1_1e3-nlenrange_10.0-25.016-nlensteps_155-bands_3-6-damp_0.3-sin-nltime_100` in 18
  chunks of 2 frequencies per group (jobs on all12h, ~30 min each + queue). Chunks 0 and 1 (17,18,21,22,25,26,29,30)
  correct. Frequencies 9, 10, 13, 14 were already repaired by job 59071 (cancelled when its groups got corrupted again
  from their 3rd frequency). Fragments: `_corrupted` (original run), `_corrupted_repair1` (job 59071),
  `_corrupted_chunk<k>_pass<p>` (chunks off tolerance, redone in a later pass). The driver ends with "all the 70
  frequencies done" or "stop after 3 passes". If it has to be stopped: `scancel` its job, kill the two python
  processes (MPPI runs the task in a child process, SIGINT does not work), then `python ~/tmp_claude/clean_placeholders.py`
  (removes the placeholder fragments, identical to their `_corrupted` copy) before starting it again.

Helper scripts (in `~/tmp_claude`, run with `~/miniconda3/bin/python`): `launch_dataset.py <dataset|none> [--prepare
"<first line of a '# restart preparation' cell>"] [--exec "<first line of a '# chunk repair' cell>"] [--dry]` (executes
the first cells and the damping 0.3 eV section of `YamboNL_Analysis.ipynb`, then runs one dataset; use `nohup ... &`);
`check_repair_progress.py [sine|Pp]`; `clean_placeholders.py`; `check_kx16_sine.py` (sine vs P&p vs delta kx16 per
frequency group); `check_restart.py`; `plot_corrupted.py` (figure good vs corrupted chi1 of the kx12 P&p run, used for
the report). Backups of job outputs/reports/LOG of the restarts: `<run>_backup_<tag>` folders next to the runs.

Next steps, in this order:
1. When both repairs end: full check of the kx16 runs (sine first harmonic vs P&p (1,0) at every frequency, < 1e-3
   on good frequencies; both vs the kx16 delta, exact below the gap; `check_kx16_sine.py`); redo any frequency still
   wrong with the same restart mechanism. Then remove the placeholder logic from the plan and note the outcome here.
2. `NL-Chi_Analysis.ipynb`: add kx16 to the damping 0.3/0.5 eV section (chi1, the keys (1,+-1), (1,+-2), chi(1,1,-1)
   on kx8/kx12/kx16): convergence kx12 -> kx16 of the cubic terms (the key question: are the chi3 converged at kx12/kx16?),
   power law in Dk of chi(1,+-1) with three grids, quadratic/cubic ratio and I_eq; add the pump test (4e6 and 1.6e7 on
   kx12, results above: 4e6 perturbative, 1.6e7 not) and the kx12 P&p run with pump 4e6 (155 frequencies, good:
   third order = 1e6 result within 0.2%). Keep the analysis concise, oriented to the goal of the phase.
   Prepared (2026-10-09, tested on a copy with kx8/kx12): `~/tmp_claude/add_kx16_analysis.py` (backs up the notebook,
   adds kx16 to the damping 0.3/0.5 eV section, a "Dependence of the second and third order terms on the k grid" cell
   with the exponent p of |chi| ~ dk^p, the sections "Pump intensity test (kx12)" and "kx12 P&p run with pump 4e6").
   To apply when the kx16 repairs end, then execute the notebook and rewrite the conclusions cell on the numbers.
3. Dedicated notebook for the yambo developers on the corrupted frequencies: list of the cases (grid, nodes, NL_CPU,
   group, first corrupted frequency = 3rd computed by the group in all cases but one (13th), size of the error),
   the figure of `plot_corrupted.py` (P(t) wrong from the first time step, the whole response reduced by 30-50%, as
   if part of the k points were missing in the group), the restart tests 1a/1b (correct runs reproducible bit by bit,
   error intermittent), the chunk repair (2 frequencies per group never corrupted), the MXM segfaults of the 2-node
   runs, the input and the yambo version (Lumen 2.1.0).
   Draft done (2026-10-09): `NL_Chi/YamboNL_Corrupted_Frequencies.ipynb`, generated by
   `~/tmp_claude/devnb/make_dev_notebook.py` (cases A-F, fragment-by-fragment comparison wrong vs correct). Findings:
   P(t) identical bit by bit up to the switch-on of the field, wrong from the first step with the field (step 12);
   projection on the correct P(t) constant within a group (e.g. 0.564 on 37 frequencies of the kx12 P&p); first wrong
   frequency = 3rd of its group in 9 of 10 corrupted groups. To be re-executed (and the summary revised on the final
   numbers) when the kx16 repairs end: before that the kx16 cases D/E compare with placeholders.
4. Commit the notebooks (`YamboNL_Analysis.ipynb`, `NL-Chi_Analysis.ipynb`) at the end of the phase (never data).

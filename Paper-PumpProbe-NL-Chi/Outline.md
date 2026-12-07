# Understanding pump and probe signal from excitonic non linear response functions

Working outline of the article (provisional title). Started on 2026-11-23 from the user's draft (kept verbatim at the
end of this file) and the discussion with Claude. Target: Phys. Rev. B (revtex4-2, can be changed later).

References to the technical notes (`Notes/main.tex`) are given with the numbers of 2026-11-23 and with the LaTeX
labels, which do not change when the notes are edited.

## Main message

The RT pump-probe simulations give the transient response Delta eps(w, tau) exactly (for a given Hamiltonian) but they
do not explain it. Built from the equilibrium non-linear susceptibilities, the same signal is a sum of terms with a
fixed dependence on the pump field, each one tied to the poles of chi3: the features of the signal can be traced back to
properties of the system. Shown on the exciton of LiF (HARTREE+SEX dynamics), IR pump at 1.55 eV, delta (attosecond)
probe.

## Structure

### 1. Introduction
Written by D. Sangalli. It contains the motivation of the approach (decided 2026-11-24; a short placeholder in
`main.tex`): the established approach is the RT simulation with explicit pump and probe, exact but
with no direct physical interpretation; the chi are properties of the system and the field enters in a way fixed by
the formalism, so building the same response from the chi explains the origin of its features.

### 2. Theory: RT vs chi approach to dchi^neq (provisional title)
Sec. 2 holds the theoretical frame of the article only (the motivation is in the Introduction).
- Rule (agreed): Sec. 2 is general (no LiF, no codes); everything specific to LiF and to the computations goes in Sec. 3.
- Subsections:
  - 2.1 Pump-probe response (DRAFTED 2026-11-24): conventions, chi^neq = (P_Pp - P_P)/E_p (Eq. 7 of the notes,
    `eq:chineq`) and how the RT computes it, delta probe, Delta eps.
  - 2.2 Expansion in the equilibrium susceptibilities (DRAFTED 2026-11-24): P^(n), dchi^(2), dchi^(3).
    Removed from 2.2 (user, 2026-11-24), to be introduced where they are needed: (a) the term with n pump fields is
    multiplied by (-1)^n when E_P -> -E_P, so the odd and even terms are separated with the two signs of the pump; with
    inversion symmetry dchi^(2) = 0 and the response is even in E_P (needed in Sec. 3, even part of the RT); (b) if
    chi3 depends only on w, the convolution theorem gives dchi^(3) = 3 chi3(w) E_P(t_p)^2, the response to the pump
    field at the probe time (possible link to the envelope at the probe time in 2.3).
  - 2.3 Pulsed pump (DRAFTED 2026-11-24, restructured on the user's request): general formulas for the Gaussian pump,
    no approximation on the envelope and no mention of the envelope at the probe time; no comment on inversion
    symmetry. Revised 2026-11-26: opening sentence (Eqs. 5-6 specialized to a pulsed pump, ranges of Omega that
    contribute, evaluated in II D); pump and its +-
    frequency terms (time and spectrum); second order (exact, sum over E^+-); third order (the four products E^+E^-,
    E^-E^+ around Omega = 0, E^+E^+ around 2wP, E^-E^- around -2wP, no a,b indices; cross terms equal by
    w1 -> Omega - w1 and permutation symmetry; chi3 at w1 = +-wP; S_0, S_+-2). Second order exact; third order with the only approximation of a pump far from resonance
    (pump arguments of chi3 fixed at +-wP). The
    monochromatic chi2_+-, chi_0, chi_+- are NOT defined here (user, 2026-11-26: useless at this level).
  - 2.4 Approximations for the pump envelope (structure of 2026-11-26, user's choice: the two approximations are
    subsubsections of one subsection, II D 1 and II D 2). Short opening: for a pulse the chi enter also away from the
    centers, the Omega dependence must be treated, two distinct approximations follow.
  - 2.4.1 Envelope at the probe time (DRAFTED 2026-11-24): the simple case, which connects to expressions already in
    the literature (to be cited: TODO). Opens with the chi taken out at the centers, where they are those of a
    monochromatic pump: definitions of chi2_+-, chi_0, chi_+- (`eq:chi_mono`, moved here 2026-11-26; reused in 2.4.2).
    Second and third order results by the convolution theorem, monochromatic limit, validity (eta >> 1/sigma; in time
    1/eta << sigma; under/overestimate before/after the maximum).
  - 2.4.2 Accumulated envelope (DRAFTED 2026-11-26): the relevant case; in the text only the idea (probe coherences,
    pump shift of the transition energies ~ f^2, accumulated phase, same weight for all the times between t_p and
    t_p + t), W(tau,t) (`eq:W`), R_0 of chi_0 (`eq:R0`), the +-2wP extension (not derived) and the final formula
    (`eq:dchi_accumulated`, Eq. 32 of the notes), limits sigma -> inf and 1/eta << sigma, correction of the
    under/overestimate of 2.4.1. Shift called "dynamical Stark shift" only (Franz-Keldysh not named: the relation with
    the dynamical Franz-Keldysh effect was put aside by the user). Derivation (two-level transitions, calibration on
    chi_0) in Appendix A: DRAFTED 2026-11-26 (Appendix A retitled "Accumulated envelope"): two-level R_eps, shift
    delta eps = c_eps (E0P^2/4) f^2 (c_eps may be complex: change of the width, same result), accumulated phase,
    delta R_eps = -i c_eps (E0P^2/4) t W R_eps, sum over transitions, calibration on chi_0 (f = 1) ->
    delta R = (E0P^2/4) W R_0; +-2wP terms by the extension of 2.4.2; second order paragraph at the end.
    Opening: the model is derived for chi_0 (slow change of the transition energies by the pump intensity); third
    order only because it is the leading one in a centrosymmetric system (Sec. 3); second order in Appendix A.
    Justification of the extension (user, 2026-11-27: NOT in the opening, where the model is explained, but after
    Eq. 15, to justify Eq. 16): the +-2wP terms oscillate with the carrier and do not strictly produce such a slow
    change, but chi_+- already contain the carrier and with a pulse only the envelope (the same f^2) changes:
    included by extending the chi_0 result, tested against the RT in Sec. 3. Same motivation for the second order
    terms (+-wP, field envelope f) at the start of their paragraph at the end of Appendix A (W_1 = mean of f,
    `eq:W1`, `eq:dchi2_accumulated`, marked as not tested).
    2026-12-01 (user): Fig. `envelope_weight` in 2.4.2 (one column, `fig_envelope_weight` of make_figures.py,
    analytical, sigma and delays from the npz files): W(tau,t) at the three delays of Fig. dchi_cuts for t = 0-4 fs,
    f^2(tau) dashed (envelope at the probe time), e^{-eta t} shaded (eta 0.6 eV); the last paragraph of 2.4.2 leans on
    it (W grows from f^2(tau) before the maximum, decreases after it).
- Reduced version of Secs. 1.1-1.3 of the notes: conventions, delta probe, chi^neq and its expansion in the
  susceptibilities (Eqs. 1-11).
- Sec. 1.4 of the notes (monochromatic pump) is not a separate part: from the general third order expression (Eq. 9,
  `eq:dchi3`) directly to the pulsed pump. Its result stays in the text: the structure
  |E_P|^2 [chi_0 - chi_+ e^{-2i wP tau} - chi_- e^{2i wP tau}] and the definitions of chi_0, chi_+- (Eqs. 16-17,
  `eq:chi3_mono`, `eq:dchi_mono`) appear as the limit of the envelope at the probe time (Eq. 26, `eq:dchi_probetime`).
  They are the basis of the DC/AC analysis of Sec. 4. Second order terms: one sentence (zero in a centrosymmetric
  system). The meaning of the DC (chi_0) and AC (chi_+-) parts is NOT discussed here but in Sec. 3, with the results for
  LiF (user, 2026-11-24).
- Envelope at the probe time: short, in the text (standard approximation; its failure is the reason for the accumulated
  envelope). Derivation in Appendix A. To be revisited while writing.
- Accumulated envelope (Sec. 1.5 of the notes, up to Eq. 32, `eq:dchi_accumulated`): probably the main theoretical
  development of the work. Salient points in the text, details of the model in Appendix A.

### 3. Pump and probe signal at the exciton peak in LiF
HSEX level only (the IP level is excluded: at most one sentence or the Supplemental Material).
DRAFTED 2026-11-27 (user's indications): III A model and computational details (DFT: QE 7.0, PBE, 80 Ry,
a = 7.70 bohr, from the xml of the SAVE of D. Sangalli; scissor 6.0 eV + stretching 1.05; Gamma-centered 16^3, 648
IBZ points; bands 3-6; HSEX kernel; Lumen 2.1.0 with the Berry phase coupling; RT parameters; chi runs with the
CRANKNIC energy map; pump intensity in the third order regime from RT 6e9 vs 6e7 x 100), III B spurious second order
terms (no computational results, user's choice; possibly in an appendix later), III C equilibrium and chi3 (Figs.
eq_hsex and chi3_hsex of the notes, provisional; IP only as the dotted line of eq_hsex), III D transient response
(line cuts at tau = -2.91, +0.09, +3.09 fs, envelope at the probe time vs accumulated, numbers of the 5-delay
analysis; map 6e7 even part vs chi accumulated with the numbers of the dense-delay outcome, AC part and centroid).
Figures made 2026-11-27 on ismhpc (scripts copied to ~/tmp_claude/paper_work, output ~/tmp_claude/paper_figures):
`eq_hsex` (Im eps only, column), `chi3_hsex` (page), `dchi_cuts` (Im Delta eps only at tau = -2.91, +0.09, +3.09 fs,
column), `maps` (page, RT even vs chi accumulated + cut at +0.09 fs); data of the map from `hsex_dense_data` of
`Notes/make_figures.py` (numbers identical to the notebook; printed in the article convention).
2026-11-30: Fig. rt_setup (pump field, envelope, t_P, probe times 11/13/16/19/21 fs with the window of the 41
delays shaded) in the RT paragraph of III A; floats placed near the text (float parameters, \FloatBarrier only
before the main sections and III B: inside the sections they force page-wide figures onto empty pages).
2026-11-29 (user's comments in the text): intro says that we compute the transient response of LiF and compare it
with the RT approach as a benchmark with the same setup; DFT with PseudoDojo scalar relativistic norm-conserving
pseudopotentials (ONCVPSP, Li 1s in valence), QE refs (2009, 2017, 2020), Lumen as a fork of Yambo (Marini 2009,
Sangalli 2019); screening cutoff 8 Ry (59 RL) and Hartree 32 Ry (339 RL); energy map of the CN integrator removed
from Sec. III by the user (to be described in Appendix B); short opening of III B on centrosymmetry.
Then (user): III A retitled "Computational details" ("model" not suited to an ab initio analysis); only the
ONCVPSP reference for the pseudopotentials (PseudoDojo dropped); paragraph on the third order regime of the RT pump
(6e9 vs 6e7 x 100) removed.
Ratios of the maxima in the article: chi/RT everywhere (the map numbers of CLAUDE.md are RT/chi: converted).
- Equilibrium: the exciton, 1 + 4 pi chi1 vs the RT probe-only run (as Fig. 9 of the notes, `fig:eq_hsex`).
- Meaning of the DC part (chi_0: follows the envelope, cycle average) and of the AC part (chi_+-: oscillations at 2wP,
  seen only with a probe shorter than the pump cycle), with the results for LiF (moved here from Sec. 2).
- Computational details of the two approaches, without heavy details: DFT (functional, lattice, 100 bands, scissor
  6.0 eV + stretch 0.05), kx16 (the 8 symmetries without inversion/time reversal), bands 3-6, HSEX kernel (collisions),
  codes and versions (named here, unlike the notes); RT: CRANKNIC 3 as, 40 fs, delta probe, QSFIELD pump; chi: sine
  and pump-probe runs, harmonic analysis (Sec. 2 of the notes, short with references, details in Appendix B),
  CRANKNIC correction (energy map).
- Spurious second order: the keys chi_(1,+-1) are not zero and the RT response has an odd part in E_P. Same origin
  (k discretization of the Berry coupling), one paragraph: removed by dropping the keys and by taking the even part of
  the RT (reversed pump).
- k convergence: PENDING (user's decision). The tests (k grid, chi2, pump intensity) are at the IP level only; at the
  HSEX level only kx16 and bands 3-6 (and the bands above 6 matter: 36% on Im eps at equilibrium, 3-6 vs 3-12). For the
  comparison of the two approaches it is enough that grid and bands are the same in both.
- Maximum pump intensity compatible with the chi up to third order (pump test of the chi; RT 6e9 vs 6e7 x 100).
- Reference figure: 2D map Delta eps(w, tau), RT vs chi, as Fig. 13 of the notes (`fig:maps_hsex`) but with the same
  approximations in both: bands 3-6, HSEX, kx16, pump 6e7 kW/cm^2 (third order regime), even part of the RT, accumulated
  envelope for the chi. 41 delays: t_p = 11.00-21.00 fs with step 0.25 fs, tau = -4.91..+5.09 fs (the 0.25 fs grid of
  the RT runs of D. Sangalli). New RT runs: handoff of 2026-11-23 in `CLAUDE.md`.
- Line cuts at a few delays, envelope at the probe time vs accumulated (as Fig. 11 of the notes, `fig:dchi_rt_hsex`):
  it justifies the model of Sec. 2.

### 4. Analysis and discussion of the non-equilibrium signal
Once the chi signal is known, its terms are analysed to understand their physical origin.
DRAFTED (first part) 2026-11-30, user's decisions: no comparison with the RT from here on (it served to validate
the method); intro with the DC/AC separation and the two maps side by side from the chi (Fig. dcac_maps, own
color scales; DC/full norm 0.975, max|AC|/max|DC| 0.18: one quick sentence only); IV A DC part: line shape
(Eqs. line, line_change), fit of (E0P^2/4) chi_0 at 6e7 (Fig. line_fit, with the three terms: strength and
broadening compensate, correlated in the fit): dE 0.6 meV, dGamma 2.3 meV, dS/S 0.2%, residual 30%; paragraph
'Origin in the poles of chi3' kept SCHEMATIC (itemize) until the physics is discussed with the user: double pole
a''=a -> K dchi1/dw (Re K Stark shift, Im K broadening from transitions to states at E_x +- wP), a''!=a mixing ->
dS, double pole <-> accumulated phase (K <-> c_eps of App. A), width eta of the intermediate coherences in Im K.
Hypothesis NOT written: 1s->2p intra-excitonic transition near wP. IV B AC part: to be written.
2026-11-30, poles paragraph rewritten as simple prose (user): Eq. poles = simple + double pole; double pole = first
order change of a pole displaced by dE - i dGamma; sum over states: double pole from exciton -> a' -> same exciton
(weight ~ sum |mu_xa'|^2/(E_a' - E_x -+ wP - i eta), Re = optical Stark shift, Im = broadening + eta), simple pole
from processes with one resonant denominator (strength). NOT written for now (user): link double pole <->
accumulated phase; the remark that only the double pole accumulates (possible origin of the residual in the tail).
2026-11-30, after the discussion: S ~ |mu_gx|^2; the probe creates the g-x coherence (polarization at E_x damped
with Gamma); a resonant denominator each time the system is in this coherence: double pole = coherence before and
after the two pump photons (exciton component x -> a' -> x, or ground state component), weight for one a'
|mu_xa'|^2/(E_a' - E_x -+ wP - i eta), the a' add up in the same displacement; simple pole = coherence only once,
the pump mixes g and x with other states (dressed states) and changes the transition dipole (strength), not
described as a sequence of transitions. Fig. processes (TikZ): double pole only (E_g, E_x, dashed E_a').
The simple pole is NOT small (dS/S 0.2% vs dGamma/Gamma 0.4%): text says the separation from the broadening
term is not sharp.
2026-12-02: Eq. line_change is now the pole form (simple + double pole), the old Eq. poles removed; after it the
imaginary parts of the shift (antisymmetric) and broadening (symmetric) terms on one line, and why Im chi_0 has the
dip slightly below E_x and the larger band above. IV B DRAFTED (short, user): interference picture; Eq. fringes,
Delta Im eps_AC = f^2 |a| cos(2wP tau + arg a), a = -i pi E0P^2 (chi_+^* - chi_-) (probe-time envelope);
crests tau_k = (2 pi k - arg a)/2wP. Numbers from `fringes_data` of Notes/make_figures.py (run on ismhpc with
export_data.py, data file `fringes`): the formula = 2wP fit of the probe-time AC map (0.1%, 0.001 rad); accumulated
AC map vs formula |a| ratio 0.92-1.02, phase <= 0.064 rad in 11-17 eV (text: less than 9% and 0.07 rad); maxima of
|a| 12.50 eV (0.83e-3) and 15.89 eV (0.76e-3), minimum 14.53 eV (0.12e-3); |a_m|/|a_p| = 3.35 at E_x; |a_p| = |a_m|
at 13.77 eV (in phase there); at the minimum the two are in antiphase (-0.98 pi) and partly cancel (NOT where they
are equal); tilt of the crests -0.49 fs/eV (chi_- region, 12.0-13.4 eV) and +0.55 fs/eV (chi_+ region, 15.0-16.3
eV), opposite because chi_+ enters conjugated. Fig. dcac_maps has four panels (DC map, AC map, |a| with the chi_+
and chi_- contributions, arg a; dotted lines E_x, E_x + wP, E_x + 2wP), from `fringes.npz`. No literature on 2wP
oscillations / dynamical Franz-Keldysh yet (user's decision pending).
2026-12-03, IV B to be revised (user: physical meaning of the AC part, with Sec. III of Volkov et al., PRB 107, 184304
(2023), fishbone of the dynamical Franz-Keldysh effect). Analysis discussed with the user: chi_- resonant at E_x
(exciton at the output, probe absorbed in the continuum at E_x + 2wP), chi_+ at E_x + 2wP (exciton at the input):
the same exciton-continuum coupling by two pump photons, in the two directions; chi_+ small at E_x (its probe photon
at 9.8 eV is in the gap). Slope of arg a = group delay t_d = mean emission time of the AC polarization after the probe
(|a|^2-weighted), tilt of the crests = t_d/(2 hbar wP); opposite signs from absorbed/emitted pump photons. Test with
the RT smoothing eta (script ~/tmp_claude/smoothing_test.py on ismhpc, 41 delays at 6e7, even part), eta 0.3/0.45/0.6/
0.8/1.0 eV: t_d lower branch 2.00/1.60/1.32/1.06/0.87 fs, upper 1.93/1.74/1.61/1.44/1.27 fs, linear response
1.11/0.72/0.54/0.42/0.35 (= hbar/2eta); tilt -0.64..-0.28 and +0.62..+0.41 fs/eV. chi formula at 0.6 eV: 1.35-1.41 and
1.63-1.68 fs. So the tilt is NOT the Floquet limit of Volkov (pi hbar/(2 wP^2) = 0.425 fs/eV, independent of eta;
close to ours at 0.6 eV only by coincidence), nor 3 hbar/2eta: t_d = hbar/2eta + about 1 fs (upper ~1.0 fs, lower
0.9-0.5 fs), i.e. the AC polarization is emitted ~1 fs after the linear one. Origin of the extra ~1 fs: open.
2026-12-07, IV B rewritten with the user: new Fig. ac_processes (one column, two diagrams in the style of Fig.
processes: (a) chi_- at w ~ E_x, (b) chi_+ at w ~ E_x + 2wP; the upper level is "the excited states b at E_x + 2wP",
NOT "the continuum": the user is not sure that there are no other excitons of the series just above E_x; shaded band
gray!35). Resonances explained on the figure; "replica" = the exciton resonance at the input of chi_+ shifted by 2wP;
the sentence on chi_+ at E_x (weak maximum, 3.35 times smaller) removed. Phase: sign explained by causality (phase of a
response grows with w) + pump phase with opposite signs for emitted/absorbed photons (a ~ chi_+^* - chi_-); slope
nearly constant in each region (+2.4 pi in 11-13.4 eV, -2.0 pi in 14.5-17 eV, linear within 0.2 rad) -> fishbone;
Volkov: tilt fixed by wP in the perturbative regime, grows with the intensity beyond it; here third order, tilt
independent of the intensity. Removed: t_d values and the comparison with hbar/2eta, the crest motion in fs/eV, the
smoothing test (kept in LaTeX comments). Note: in Volkov the upper branch is the emission of two pump photons
(opposite to here): no branch-by-branch comparison.
Discussed and NOT written (user, 2026-12-07): phase growth of chi_+- vs chi1 (chi3_hsex.npz). chi1 0.5 pi in 11-14 eV
(background keeps Re chi1 > 0), slope max 0.92 fs at 12.8 eV; chi_- 2.1 pi in 11-13.4 eV, 2.0 fs at 12.7 eV; chi_+
1.9 pi in 14.5-17 eV, 1.9 fs at 15.8 eV: slopes ~2x (two resonant denominators, x and b, phases add). But over
11-17 eV chi_- grows by 5.7 pi and chi_+ by 3.6 pi with nearly constant slope (not explained by two lines: many
states b; same open point as the extra ~1 fs delay).
- Literature: "model + delta pump" (to be clarified by the user).
- Proposals of Claude (to be discussed):
  - DC part first (98% of the map; it survives with a probe longer than the pump cycle), then the AC part (it needs a
    probe shorter than the pump cycle).
  - DC part: change of the line shape of the exciton near its equilibrium energy. From the fit of the notes it is mainly
    a broadening (symmetric shape +, -, +) with a small blue shift: avoid calling it a "derivative feature".
    - RT: phenomenological interpretation as a change of the exciton parameters dE, dGamma, dS. In the notes the fit is
      done on chi_0 (Sec. 3.5.3, `sec:lif_delay_bands`); here do it on the DC part of the RT signal (what one can do
      with the RT, or an experiment, alone).
    - chi: microscopic reason, the poles of chi3. Why does it happen? Idea to be verified (new work, not in the notes):
      chi3(w; w, wP, -wP) has terms with two denominators at the same frequency w, a double pole at the exciton that
      gives the shape dchi1/dw; the coefficient is a sum over the states reached with one pump photon (E_x +- hbar wP):
      its real part gives the Stark shift, its imaginary part the broadening when those states are real.
  - AC part: oscillations at 2wP (Sec. 3.5.2 of the notes, `sec:lif_delay_2wp`): poles of chi_+-, replica of the
    exciton at E_x + 2 hbar wP, interference picture.
  - Message of the section: each feature of the map corresponds to a pole of chi3.

### 5. Conclusions
With the outlook: Delta R/R (the experimental observable), intensities beyond the third order, ...

### Appendices
- A. Envelope of the pump: derivation of the envelope at the probe time and of the accumulated envelope.
- B. Non-linear susceptibilities from the real-time polarization (Sec. 2 of the notes). DRAFTED 2026-12-01, short
  (user: conventions and method, no long explanations): monochromatic fields and damping (`eq:sine_field`), one field
  (fit unnumbered, chi^(n)(nw) = P(nw)/E(w)^n in terms of the fit coefficients, `eq:chi_n`), two fields (fit
  `eq:fit_mixing`, Eq. 39 of the notes, with the resolution of the frequencies of a non periodic signal; keys
  `eq:chi_nm`, their relation with chi2/chi3 and the degeneracy factors `eq:keys`), third order susceptibilities
  (`eq:chi_from_keys`, Eq. 41 of the notes); the paragraph on the energy map of Crank-Nicolson was removed by the user
  (kept as a LaTeX comment); convergence with the k grid: PENDING, HSEX chi runs on kx8 and kx12
  (handoff of 2026-12-01 in CLAUDE.md; user's choice instead of the IP figure of the notes): figure |chi_(1,1)| on
  kx8/kx12/kx16, possibly chi_0.
  2026-12-03: runs done (cluster session, numbers in CLAUDE.md), data `kgrid_hsex.npz` (`hsex_kgrid_data` of
  Notes/make_figures.py). Fig. kgrid_hsex (column, `fig:kgrid`): top |chi_(1,1)| on the three grids (log scale,
  10-20 eV) with an inset of the medians of |chi_(1,+-1)| vs n and a guide ~ n^-3; bottom Im chi_0 (10.95-17.05 eV).
  Paragraph written (user's go): chi_(1,+-1) down by ~3 per refinement, medians ~ n^-3 (Berry phase discretization,
  not negligible on 16^3); chi_0 12^3 -> 16^3 14% rel. rms in 11-17 eV, mostly a 0.02 eV red shift following the
  exciton; 8^3 not adequate. Sec. III B (user): the spurious chi decrease as n^-3 (Appendix B); their contribution to
  P is linear in E_P, the cubic one quadratic, so at the pump intensities of the third order regime it is not
  negligible and it is removed (no "grids we can afford": compare the contributions to P, not chi2 with chi3).
  Fig. kgrid_hsex: one legend for both panels, in a row below them.
- (C. Correction of the integrator: now a paragraph of Appendix B.)

## Figures (provisional)
| # | Content | Source |
|---|---------|--------|
| 1 | Equilibrium spectrum (HSEX): RT probe-only vs 1 + 4 pi chi1 | notes Fig. 9, `eq_hsex` |
| 2 | Map Delta eps(w, tau), RT even part vs chi, 6e7, 41 delays | new, needs the new RT runs |
| 3 | Line cuts at a few delays, envelope at the probe time vs accumulated | notes Fig. 11, `dchi_rt_hsex` |
| 4 | Im chi_0, chi_+, chi_- (poles) | notes Fig. 10, `chi3_hsex` |
| 5 | DC part: exciton line fit | notes Figs. 16-17, `dc_hsex`, `line_fit_hsex` |
| 6 | AC part: 2wP amplitude and phase, traces vs the delay | notes Figs. 14-15, `ac_hsex`, `ac_traces_hsex` |
| ? | Setup: pump envelope and probe times | notes Fig. 1, `rt_setup` |
| ? | W(tau,t) of the accumulated envelope at three delays (Sec. 2.4.2) | new, `envelope_weight` (2026-12-01) |

Figures 4-6 will be redone on the new runs where possible (pump 6e7, even part, bands 3-6). Figure code:
`make_figures.py` of this folder, with the data and the calculations taken from `Notes/make_figures.py`.

## Open points and decisions pending
- k (and bands) convergence at the HSEX level: pending (user). 2026-12-01: HSEX chi runs on kx8 and kx12 requested
  (handoff in CLAUDE.md), for chi_(1,+-1) in Appendix B and the k convergence of chi1, chi_0, chi_+-; bands: open.
- "literature: model + delta pump" in Sec. 4: to be clarified.
- Envelope at the probe time: in the text for now, to be revisited while writing.
- Authors: M. D'Alessandro, C. Attaccalite, M. Grüning, D. Sangalli (order of 2026-11-26); affiliations still placeholders in
  `main.tex`.
- Material listed in the "Reminder for the article" of `CLAUDE.md` (computational details, codes and versions, relation
  with the simulations of D. Sangalli, validation of the extraction, a posteriori broadening, corrupted frequencies of
  yambo_nl, outlook): to be placed.
- RT runs of D. Sangalli (6e9, bands 3-12): at most for the comment on the pump intensity.

## Original draft (user, 2026-11-23)

```text
TITOLO : UNDERSTANDING PUMP AND PROBE SIGNAL FROM EXCITONIC NON LINEAR RESPONSE FUNCTIONS

1)Introduction

......la scrivera Davide successivamente….

2) Theroy : RT vs Chi approach for the dneq_chi (titolo provvisorio e indicativo)

Qui dobbiamo dire che l'approccio consolidato per calcolare il dchi_neq è quello delle simulazioni RT con il pump and probe
esplicito, EQ 7 delle note nella quale si dice che le P_Pp e P_p di omega sono le FT delle polarizzazioni funzioni del tempo
calcolate esplicitamente. Questo approccio però ha il limite che non consente una intepretazione fisica diretta del risultato ottenuto.
Da questo punto di vista riuscire a costruire la stessa risposta con le non-linear chi puo consentire di comprendere e spiegare
l'origine delle features del segnale calcolato perché le chi rappresentano una caratteristica del sistema e il campo esterno interviene
in un modo ben definito dal formalismo (che poi spieghiamo dopo)


In questa sezione vanno inseriti anche gli aspetti tecnici per la costruzione del dchi_neq con le chi di non equilibrio. 
Quanti e quali dettagli è una cosa che devo ancora capire bene, visto che dobbiamo scrivere un articolo (probabilemte un PRB)
e non delle note didattiche. Bisogna sicuramente mettere una versione ridotta dei paragrafi da 1.1 fino a 1.3 per fissare notazioni/convenzioni
e definire le formule fondamentali. 
La sezione 1.4 invece non la metterei nel flusso di questa sezione del lavoro, puo andare al limite in appendice.
Va invece discussa la sezione 1.5 che rappresenta probabilmewnte lo sviluppo teorico piu importantedel lavoro e bisogna arrivare alla eq 32
che rappresenta il punto finale per il calcolo delle dchi_neq. Nel testo metterei i punti salienti e rimandeiamo all'appendici per i dettagli del
modello di accumulated envelope. Per quanto riguarda il caso semplice di envelope at the probe time, metterei in appendice anche quello, ma non 
sono sicuro, vediamo in corso di stesura

3) Pump and probe signal at the ex peak in LiF. 

La figura di riferimento di questa analisi è la  : Fig 13 (2d map RT vs NLCHI - delay -5,5 step 0.25 Even contribution per campo ordine 6*10^7). 
Che andra ricostruita usando le stesse approssimazioni (numero di bande, valore del campo, selezione del contributo even in 
entrambi gli schemi di calcolo). 

Dopo aver copmletato l'analisi teorica in 2 mostriamo il confronto computazionale dei due approcci (solo per il caso HSEX).
In questa sezione ci sono quindi i dettagli computazioanli per ottenere i risultati nei 2 approcci. Qui si puo parlare (senza eccessivi dettagli che
rendono il discorso pesante) delle convergenze rispetto a k, del problema delle chi2 che non sono subito zero e di contro del fatto che il segnale
odd calcolato in RT non è zero e che quindi va rimosso. Anche un commento sull'intensità massima del campo comptabilie con le chi fino al terzo ordine


4)Analysis and discussion of the NEQ signal

Once that the NLCHI signal is known we can analize the various terms to understang their physical origin

	literature : model +  delta pump

Signal anaylsis :

	AC PART : oscillations
	DC PART : derivative feature close to the equilibrium excitonic energy. 
			RT -> interpretation in term of the shift of the exciton paramters
			CHI -> properties of chi3 poles. Why this happens ? 
```

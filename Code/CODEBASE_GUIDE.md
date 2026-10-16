NSCool modified: source and execution guide
=========================================

This guide describes the source inspected on 2026-10-16, including the current
`Y+K` configuration. It is a static analysis of the implementation, configuration,
and sample existing outputs. No simulation was run, no physics coefficients were
independently checked against publications, and no numerical source was changed.

The project evolves the thermal state of a spherical neutron star on a supplied
stellar structure. Its distinguishing additions are Xi-minus hyperons and kaon
condensation, including extra direct-Urca channels and density-dependent proton
pairing models. Stellar structure is read from a TOV profile; this cooling
executable does not generate that profile or solve the core EOS dynamically.

**Execution and data flow**

```mermaid
flowchart TD
    A[Master file in Model_1] --> B[Read EOS, profile and physics settings]
    B --> C[Build radial grid and interpolate composition]
    C --> D[Fermi momenta, Urca thresholds, effective masses, Cv/T and Tc]
    D --> E[Initialize redshifted temperature and luminosity]
    E --> F[Predict next time step]
    F --> G[Evaluate emissivity, heating, heat capacity and transport]
    G --> H[Finite-difference derivatives and Newton correction]
    H --> I[Envelope boundary and convergence checks]
    I -->|iterate| G
    I -->|reject and reduce dt| F
    I -->|accept| J[Write diagnostics and select next dt]
    J -->|continue cooling| F
    J -->|termination| K[Next model or exit]
```

`NSCool.f` is the only active main program. It asks for a filename on standard
input and prepends `Model_1/`. All other paths are interpreted relative to the
process working directory, normally the repository root one level above `Code/`.
The master file supplies the EOS format tag, crust EOS, core EOS, stellar profile,
eight physics/layout parameter files, the general run-control file, and three
output names. Multiple model blocks can be processed in the same invocation.

The initialization sequence at `NSCool.f:271` is order dependent:

1. `grid` or `grid_strange` reads and resamples the stellar structure.
2. `get_core_chemistry` reads the core EOS and interpolates species fractions.
3. `get_crust_chemistry` uses the core boundary composition to join the crust;
   it also computes baryon-coordinate increments.
4. `get_fermi_momenta` calculates momenta and direct-Urca flags.
5. `get_effective_masses` uses selected fits where masses were not supplied.
6. `get_spec_heat_degenerate` precomputes coefficients of degenerate heat capacity.
7. `get_Tc` selects and evaluates pairing models.
8. `get_degenerate_density` prepares the envelope density limit.
9. The main program constructs redshift/geometric factors, initializes optional
   heating and accretion, initializes the temperature profile, and opens outputs.

**Where responsibilities live**

| Source | Responsibility and important behavior |
|---|---|
| `NSCool.f` | Initialization orchestration, implicit thermal solve, adaptive time stepping, luminosity integration, termination and model loop. |
| `NSCool_READ.inc.f` | Positional input parsing and unit conversions. |
| `NSCool_INIT_TPROF.inc.f` | Initial redshifted temperature profile, optional envelope density adjustment and conductive luminosity. |
| `NSCool_OPEN.inc.f` | Initial structure output and cooling/profile output headers. |
| `NSCool_PRINT.inc.f` | Cooling curve and radial snapshots. |
| `precool.f` | Grid, EOS interpolation, chemistry, Urca thresholds, effective masses, heat-capacity coefficients and pairing selection. |
| `neutrino.f` | Dispatches and combines neutrino channels by density, phase and switches. |
| `neutrino_core.f` | Nucleonic modified/direct Urca, bremsstrahlung, hyperon/kaon direct Urca, generic fast emission, pairing suppression, nucleon PBF and quark processes. Some advertised processes are stubs. |
| `neutrino_crust.f` | Electron-electron and electron-ion bremsstrahlung, plasma, pair, photo, synchrotron and bubble processes; also an unconnected pasta direct-Urca routine. |
| `spec_heat.f` | Species heat capacities, pairing corrections, ions, photons, electrons outside the degenerate approximation, and quark heat capacity. Kaon contribution is zero. |
| `conductivity.f` | Core/crust/strange-matter transport dispatch. |
| `conductivity_core.f` | Lepton and baryon scattering calculations. Selected option 2 returns only electron plus muon thermal conductivity. |
| `conductivity_crust.f` | Solid/liquid/envelope transport, phonon/ion/impurity/electron scattering and composition fits. |
| `opacity.f` | Kramers opacity or effectively disabled photon diffusion; legacy tabulated routine also remains. |
| `boundary.f` | Converts local envelope-base temperature to local effective surface temperature using the selected fit or table. |
| `density.f` | Inverts pressure for finite-temperature envelope density using Newton iteration; includes electron and ion pressure. |
| `tc.f`, `tc_Ioffe.f` | Pairing curves, mostly tabulated cubic splines plus analytic Ioffe forms. Custom proton curves take baryon density rather than Fermi momentum. |
| `eff_mass.f` | Effective-mass fits and interpolations. |
| `heating.f` | Optional deep crustal, deposited, conversion, vortex, Joule and field-decay heating. Several dormant paths need repair before use. |
| `accretion.f` | No accretion, transient rising/decaying bursts, or step bursts; rate conversion and radial velocity. |
| `rotation.f` | Magnetic spin-down update and approximate moment of inertia. |
| `magnetic.f`, `Bfield/*.inc.f` | Legacy dipole initialization and induction solve; the main-program includes are commented out. |
| `Tools.f` | String length and one-/two-dimensional spline helpers. |

**Storage conventions and units**

The code uses fixed-form Fortran, extensive `COMMON` blocks and
`implicit real*8 (a-h,k-z)`. Without explicit declarations, names starting with
I or J retain default integer typing; K through N are included in the real range.
There are no module interfaces to check most procedure arguments. Include files
define shared storage, not independently executed modules. A change in a shared
layout requires rebuilding all users.

| Data | Meaning |
|---|---|
| `profile_star.inc.f` | `rad`, `rrho`, `pres`, `emas`, `phi`, `dvol`, `debar`, `rhod`; grid boundaries `icore`, `idrip`, `ienv`, `imax`. |
| `profile_comp.inc.f` | Baryon density `bar`, species fractions, hadronic volume fraction `fhad`, condensate angles, and crust `A_cell`, `A_ion`, `Z_ion`, `v_ion`. |
| `fermi.inc.f` | Fermi momenta and effective-mass ratios, including added Xi and kaon variables. |
| `pairing.inc.f` | Intended shared critical temperatures, model selectors, scaling factors and the singlet/triplet boundary `isf`; see the missing-comma defect below. |
| `spec_heat.inc.f` | Temperature-independent heat-capacity coefficients and heat-capacity controls. |
| `control_nu.inc.f` | Neutrino switches, phenomenological fast-emission parameters and Urca flags. |
| Remaining control includes | Transport, heating, accretion and magnetic settings. |

Temperature unknowns live at odd radial indices. Luminosity unknowns live at
even indices, with `lum(0)=0` at the center. `imax`, `icore`, `idrip` and the
envelope boundary convention are odd. Arrays generally run from 0 to
`isize=10000`. The grid uses approximately equal-volume core zoning and
logarithmic density zoning in the crust.

The evolved `temp` is `T_local * exp(phi)`. The evolved `lum` is
`L_local * exp(2*phi) / L_sun`. Microphysics receives local temperature through
division by `ephi`. Internal radii are cm; profile input and radial output use m.
Mass density is g/cm^3, pressure is dyn/cm^2, enclosed mass is in solar masses,
`bar` is fm^-3, Fermi momenta are fm^-1, and `mst*` values are ratios to free
particle masses. Emissivity/heating are erg/cm^3/s and volumetric heat capacity
is erg/cm^3/K.

In `grid`, `dvol(i)` covers the shell between `rad(i-1)` and `rad(i)`;
`dvol(i)+dvol(i+1)` is used for an odd temperature zone. The comment in
`profile_star.inc.f` describes the indexing differently; follow the implementation.
`debar(i)` is the mean baryon density times `dvol(i)`, retaining the code's mixed
fm/cm scaling.

Time integration uses seconds internally. `time0` and initial `dtime` inputs
are multiplied by seconds/year. `timemax` is compared to `time/year`, so it is
interpreted as years despite the comment in `NUM_PARAM.dat`. `dtlimit` remains
in seconds. Snapshot times and cooling-curve ages are in years.

**The numerical solve**

The time loop starts at `NSCool.f:388`. A predictor extrapolates temperature and
luminosity using the previous accepted step. At each Newton iteration it evaluates
microphysics at the trial temperature and at a slightly lower temperature to
estimate derivatives numerically.

Writing `Ttilde` and `Ltilde` for the evolved variables, the interior residuals
implemented around `NSCool.f:681` have the form:

```text
transport: Ltilde + mean(fp) * a2ephin * dTtilde/da = 0
energy:    (Ttilde_new - Ttilde_old)/dt + fq * dLtilde/da + fr = 0

fp = (thermal_conductivity + radiative_conductivity) * bar / L_sun
fq = bar * L_sun / Cv
fr = exp(2*phi) * (Q_neutrino - H) / Cv
```

There is also a contraction term in `fr`, but the main program sets its multiplier
to zero. The derivatives use neighboring staggered grid values and sums of
`debar`. Forward elimination builds `fj` and `fk`; the surface condition is
solved separately by Newton iteration, followed by back substitution. Corrections
are limited before updating the trial solution.

The usual outer condition equates redshifted surface luminosity to the photon
luminosity inferred from the envelope relation `fteff`. Option 15 instead fixes
the envelope-base temperature. This can permit negative surface luminosity when
the surface heats the star. Convergence uses relative temperature and luminosity
corrections; the magnetic correction is forced to zero in the current main loop.

Too many Newton iterations, a divergent surface solution, or excessive thermal
change can restart the step with a shorter `dt`. Accepted steps adjust `dt` using
thermal change, iteration count, growth caps and optional burst/heating event
times. Termination uses maximum age, minimum effective temperature or maximum
step count. These are convergence controls, not a demonstrated global error bound.

**Current Y+K setup**

The present `../Model_1/Cool_Y+K.in` points to
`EOS/Y+K_EOS-300-L65_Cat.dat` and
`TOV/Profile/Y+K_EOS_300/Prof_2.10.dat`. The profile header identifies the same EOS.
The core reader consumes 22 columns: density, pressure placeholder, baryon
density, nine species fractions through Xi and kaons, eight effective-mass ratios,
and the kaon angle. Core chemistry is interpolated in log mass density; baryon
normalization and charge neutrality are checked with relatively loose tolerances.

The added physics travels through this chain:

```text
EOS Y_Xi, Y_K, m*_Xi, m*_K, thetaK
  -> interpolated composition and effective masses
  -> kfxi/kfki and idurca_xmla/kmn/kmp/kmla/kmxi
  -> pairing and heat-capacity coefficients
  -> nudurca_h emissivities and suppression
  -> neutrino qtot -> thermal residual
  -> per-channel radial and integrated diagnostics
```

`thetaK` and the older `theta_k` are distinct Fortran identifiers. `thetaK` feeds
the added channels; `theta_k` feeds the older `nufast` kaon prescription. Their
initialization must not be conflated.

The present settings specify:

- A 2.10-solar-mass profile; existing output reports radius about 10.99 km.
- Core boundary density 1.6e14, neutron-drip density 4.31e11 and outer grid
  density 1e10 g/cm^3. The grid produces `icore=199`, `idrip=377`, `imax=491`.
- `rhoenv=1e8`, below the outer grid density. Consequently `ienv=imax+2` and
  the finite-temperature envelope-density loops do not execute for this setup.
- Accreted-envelope fit `ifteff=3`, `eta=1e-7`. This is an envelope composition
  choice; the accretion-rate switch is separately zero.
- Neutron singlet selector 4, neutron triplet selector 5, proton selector 8
  (`tdp1_shallow`), Lambda/Xi pairing selectors zero, and no selected quark pairing.
- Crust transport option 3, core option 2, impurity parameter 1e-10, and disabled
  radiative transport (`iopacity=0`).
- Direct Urca and nucleon PBF enabled; heating, accretion and field evolution off.
- Initial temperature parameter 3e10 K, stopping effective temperature 1e5 K,
  maximum age 2e10 years, and first time step 1e-12 years.

Directory names such as `NScool300_Deep_higheta` do not determine the physics;
the actual pairing input currently selects the shallow proton model.

**Implemented physics versus placeholders**

Nucleonic modified Urca and bremsstrahlung use temperature-to-the-eighth-power
prefactors with pairing reductions. Hadronic direct Urca includes electron/muon
branches and temperature-to-the-sixth-power prefactors. The Urca flags encode
0=disabled by kinematics, 1=electron branch, 2=electron plus muon branches.
The added kaon channels require a nonzero kaon fraction and apply a `2*k_b > k_l`
condition; their rates contain `thetaK**2`. Pairing affects emissivity, heat
capacity and transport through different reduction functions.

Lambda and Xi PBF outputs are explicitly set to zero in the ordinary-star branch.
Hyperon modified Urca and hyperon bremsstrahlung routines return zero. `tcxm1_bb`
also returns zero. Both kaon heat-capacity paths are zero; the proposed bosonic
helper `cvt3_deg` is a stub. Pasta direct Urca exists but its dispatcher calls are
commented out. The magnetic includes and dipole initialization are disconnected
from the main program. Strange/quark branches retain incomplete prescriptions
and require a separate validation effort before use.

**Outputs and reproducibility**

`Star_*.dat` contains initial structure, composition, critical temperatures and
Urca flags. The modified core rows use particle fractions, but crust rows still
print momenta in positions under the modified header; a single uniform parser
should not assume the same column semantics throughout that file.

`Teff_*.dat` contains step, age, redshifted effective temperature, photon/neutrino/
heating luminosities and selected individual neutrino luminosities. The individual
channels are a subset of the processes in the dispatcher. `Temp_*.dat` contains
snapshots with local temperature, local luminosity, geometry and selected local
emissivities. Temperature and luminosity are interpolated to the requested output
time; emissivity columns are taken from the step's physics evaluation rather than
interpolated to that same time.

Output files are opened with `status='new'`. All three currently configured output
paths already exist. The shell wrappers work around this by deleting outputs and
editing master-file lines in place. They were inspected but not executed.

The makefile selects `ifort -O3 -m64 -traceback`, compiles 20 Fortran source units,
links `NSCool.out`, and copies it to the repository root. Most object rules omit
shared include dependencies, so changing a common-block include can leave stale
objects. The bundled executable is Linux x86-64 ELF; the current machine is macOS
ARM64, and no `ifort`, `ifx`, `gfortran` or Flang executable was found on PATH.
The physics filename list also contains old absolute paths; whether they are
needed depends on which legacy routines are selected.

Existing outputs and objects are historical artifacts. Their presence does not
show that the current edited source builds or that they were generated from it.
Files beginning `._` are metadata companions, not additional Fortran sources;
files ending `~` and `precool.f_bkup` are backups outside the active make target.

**Source-level defects and limitations found**

These observations are based on source inspection and small read-only Python
checks of fixed-form statement joining and table sizes. They are not compiler or
runtime test results.

| Location | Finding and consequence |
|---|---|
| `neutrino.f:299` | Missing `+` before the continued `qfast` token. Fixed-form whitespace removal produces `qdurca_kmxiqfast`, an implicitly declared, uninitialized variable. The intended Xi/kaon and fast-channel contributions are not added correctly to `qtot`. |
| `pairing.inc.f:14` | Missing comma between `tcxm` and `tcuu` across continuation lines produces scalar name `tcxmtcuu` in `COMMON`. The separately dimensioned Xi and uu arrays are therefore local to each procedure rather than shared as intended. |
| `precool.f:1598` | Neutron triplet selector 5 calculates `temp=tcn3_t72_m1(kfn(i))*fn3p2` before the `do i=0,idrip` loop, using the prior loop index and applying one value to every zone. This selector is active in the current configuration. |
| `tc.f:2023` onward | Custom proton table lengths disagree with dimensions: shallow 26 values versus 27 declared; medium 27 versus 37; revised deep 28 versus 47. Original deep declares `uB0/Tc0` but initializes undeclared `uB2/Tc2` with 36 values each. These are source initialization defects that prevent a reliable clean build/use. |
| Same proton tables | Shallow and both deep density lists contain descending points, violating the ordered-grid assumption of the binary search and spline evaluation. `t0` is also omitted from the explicit saved arrays while a saved flag skips its later initialization. |
| `NSCool.f:1056` | Total neutrino/heating integration advances over every radial index, while `qnu` and `heat` are evaluated only on odd indices. It reads undefined even-index elements; zero-filled storage can hide this error. |
| `NSCool.f:1108` | Lambda/Xi PBF luminosity accumulators are incremented without the per-step zeroing used for other channel luminosities. These channels currently return zero, but the accumulators still lack defined initialization. |
| `spec_heat.f:212` | Xi heat-capacity pairing reduction divides by `tcsp` (Sigma-plus) where the surrounding branch is based on `tcxm`. The interpolation denominator has the same mismatch. |
| `neutrino_core.f:634` | Xi-to-Lambda direct-Urca reduction uses `min(rsm,rxm)`; `rsm` is fixed at one. Lambda pairing is omitted from this channel's reduction. |
| `precool.f:1782`, `1805` | Gaussian hyperon gap branches use `delkf_l1s`/`delkf_x1s`, while the initialized names end in `1s0`; they also modify the neutron pairing boundary `isf`. The Xi branch compares against `tcla`. These selectors are currently inactive. |
| `precool.f:302` | Added Xi/kaon fractions and angles are interpolated unconditionally, but several older EOS format branches do not initialize their input arrays. The Y+K branch initializes `thetaK_t` but not legacy `theta_k_t/theta_p_t`. |
| `heating.f:106` | Deep-crust initialization writes `/pycno/qpycno`, while the evaluator reads `/deep_crust/q_deep_crust`. The initialized data are not the data used by the heat source. The initialization loop also references `rrho(i-2)` at its final odd index. |
| `heating.f:60` | The dormant Joule-heating call passes an extra positional argument to `conduct`, shifting subsequent arguments relative to its definition. |
| `NSCool_OPEN.inc.f:100` | Direct-Urca header threshold detection tests only flag 1, omitting zones with both lepton branches (flag 2). Header summaries can misdescribe the active core. |

The existing uncommitted change at `tc.f:2325` correctly changes the assigned
function result to `tdp1_deep_new`. It was preserved. It does not fix the table
length, ordering or persistence problems in that function.

The kaon emissivity normalization also deserves a physics review: unlike the
neighboring baryonic Urca formula, it uses `abs(yelect)/0.16` without `bar`, even
though `yelect` is a fraction. This is an implementation discrepancy to compare
against the intended prescription, not a formula correction established here.

**Practical verification boundary**

The execution structure, active selectors, storage conventions, data paths and
the defects above are now mapped. Reproducing scientific cooling results still
requires a compatible compiler, repair of build/source defects, and controlled
numerical validation. Meaningful checks would include emissivity-sum consistency,
species heat-capacity consistency, Urca threshold behavior, gap interpolation at
table knots and cutoffs, timestep/grid convergence, and a reference cooling curve
with recorded inputs and compiler options. None of those runtime checks has been
claimed as completed by this review.

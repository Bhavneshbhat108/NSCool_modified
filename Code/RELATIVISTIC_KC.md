# Relativistic kaon-condensate emissivities

The Y+K branch now evaluates the unpaired rates in T. Muto's
`emisKC_general.pdf` (16 October 2026), Eqs. (6), (11), (17), (20),
(23), (26), and (30). Mass definitions follow page 2 of
`note-on-emissivity-Table.pdf`. The seven channels are np DU, Lambda-p DU,
nn KU, pp KU, Lambda-Lambda KU, Xi-Xi KU, and the newly added n-Lambda KU.

## Selecting the calculation

Run NSCool from the repository root, as before. The optional file
`Code/Data_Files/KC_PARAM.dat` supplies two integers on its first line:

| Setting | Values |
|---|---|
| `INU_KC` | `0`: legacy rates; `1`: relativistic PDF expressions; `2`: their nonrelativistic approximation |
| `IKC_MASS` | `1`: EOS columns are Dirac/free mass ratios; `2`: Landau/free mass ratios |

The supplied setting is `1 1`. A missing file selects legacy rates.
These controls apply only to the `Y+K` EOS format. The existing global
`inu_durca` switch still enables/disables the whole hadronic DU/KU dispatcher.
Mode 2 retains the exact angle factors, separate lepton thresholds, and
Dirac masses in the leading nonrelativistic bracket; it is not mode 0.

## Mass definitions and input mapping

For baryon b, the note defines

```
M_D(b) = M_b - g_sigma,b <sigma> - g_sigma*,b <sigma*>
         - Sigma_Kb (1 - cos(theta))
M_L(b) = [(1/p) dE_b/dp]^-1 at p=p_F
       = sqrt(p_F(b)^2 + M_D(b)^2).
```

The equality assumes the momentum-independent interaction used in the PDF.
The supplied EOS effective mass already contains the scalar-field and kaon
contributions. The implementation does not subtract them a second time.
With Dirac input it derives Landau masses; with Landau input it derives
`M_D = sqrt(M_L^2 - p_F^2)`. An invalid Landau mass stops the calculation
with the zone and baryon error code (11=n, 12=p, 13=Lambda, 14=Xi).
Only relative roundoff of order 1e-12 in the squared-mass relation is tolerated.

The note describes a separate table: M:P (`rxpmL`, `rxnmL`, `rxlamL`,
`rxximL`) contain **Landau/free** ratios; Q:T (`rxpmD`, `rxnmD`, `rxlamD`,
`rxximD`) contain **Dirac/free** ratios, in p,n,Lambda,Xi order. Its A:AH
layout is not the NSCool stellar EOS format and cannot be used as that file
without conversion. Only the descriptive PDF, not this numeric table, was
provided.

The existing 22-column NSCool Y+K EOS supplies just one set: column 14
`mstp`, 15 `mstn`, 16 `mstla`, and 20 `mstxm`. Their legacy labels do not
establish which set was exported. The Dirac default is explicit, not a
claim of proven provenance: 149 of the 175 core rows in
`EOS/Y+K_EOS-300-L65_Cat.dat` violate `M_L >= p_F` if interpreted as Landau
masses; EOS-400 similarly has 109 invalid rows out of 135. To use Landau
inputs, put the note's M:P ratios into those four
EOS columns and select `IKC_MASS=2`; for Q:T use `IKC_MASS=1`.

This selector controls the new emissivity calculation only. Existing heat
capacity, transport, and other reaction routines still use their original
mass treatment; this is not a complete revision of all RMF microphysics.

## Units, thresholds, and reductions

`neutrino_kc.f` takes local T in K, theta in radians, kF in fm^-1, and
dimensionless mass ratios. It converts momenta to MeV with
`hbar*c = 197.3269804 MeV fm`, uses the four free baryon masses specified
in the PDF and `m_pi = 140 MeV`, and returns erg cm^-3 s^-1.

Electron and muon contributions are evaluated independently. Chemical
potentials are reconstructed from each interpolated lepton momentum as
`sqrt(p_F^2 + m_l^2)`; the electron rest mass is retained. The existing EOS
has no chemical-potential column. The code does not enforce equality of the
two reconstructed potentials after table rounding/interpolation.

Each lepton requires a populated Fermi sea and strict triangle inequalities
`abs(p1-p2) < p_l < p1+p2`. Equality gives zero, as the PDF specifies.
All rates scale with T^6. The condensate factors are cos^2(theta/2) for np,
cos^4(theta/2) for Lambda-p, sin^2(theta) for BB, and sin^2(theta/2) for
n-Lambda, with their respective Cabibbo factors. No extra inverse-reaction
factor is applied. The PDF's rounded cgs coefficients are used directly;
its separately rounded NR coefficients agree within their quoted precision.

`nudurca_h` applies the USB baseline's pairing reductions after these rates,
including `min(R_n,R_p)` for nucleonic DU. The USB proton pairing tables
in `tc.f` are retained.
For n-Lambda it uses `min(R_n,R_Lambda)`, an extension of the existing
hyperon prescription, not a pairing calculation derived in the supplied
PDF. `neutrino` applies the hadronic volume fraction once. Xi-Lambda DU
and Sigma channels retain their older rates.

## Integration and outputs

The new `qdurca_knla` channel participates in the total emissivity, the
temperature-perturbed Newton evaluation, and redshifted luminosity sums.
It is appended as `e_KUNL` in temperature profiles and `L_KUNL` in cooling
outputs; the core diagnostic adds `nLKU`. The new threshold flags retain
0=closed, 1=electron only, 2=both and add 3=muon only. Cooling headers
record both control settings.

Related corrections repair the missing `+` in the total neutrino sum,
the missing comma in the Xi pairing COMMON block, integration over
uninitialized even grid slots, and missing resets of Lambda/Xi PBF
luminosities. Y+K now initializes the distinct legacy condensate angles
to zero. Include dependencies force a consistent rebuild of COMMON users.
Consequently, mode 0 retains the old rate formulas but does not promise
bit-for-bit reproduction of outputs affected by those bugs.

## Verification and remaining limits

Run `python3 tests/test_neutrino_kc.py` with gfortran available (`FC` may
override it). Alternatively set `F2C` to Netlib f2c, `F2C_INCLUDE` to its
header directory, and `CC` to a C compiler. No generated C is committed.

The tests execute the actual kernel and cover the mass relation and inverse,
equivalence of both conventions, rejected inputs, mixed-channel reference
values, BB closed forms, PDF NR coefficients, the low-momentum limit,
T^6 scaling, angle factors, strict thresholds, muon-only reactions,
absent species, and all current EOS core rows in both new modes.

The extension was reapplied to USB baseline commit `7a94f2a` on 2026-12-09.
The kernel tests cover all 175 EOS-300 and 135 EOS-400 core rows in both
new modes. Plain `make` uses gfortran with legacy syntax, static local
storage and backtraces. Changing the makefile also rebuilds the objects.
The executable is copied to the repository root by the existing recipe.

Run `python3 tests/test_cooling_kc.py` for full-program integration checks.
It builds in a temporary directory and leaves the working model inputs and
existing outputs untouched. The checks cover all three modes, the missing-file
legacy default, invalid controls, incompatible Landau input, output column
counts, finite values, and the printed channel luminosities against the total.
Invalid controls and incompatible masses terminate with a nonzero exit status.

Validation on 2026-12-09 with gfortran 16.2.0 passed all 14 kernel tests and
all four integration tests. The default EOS-400 model completed 170 steps
in mode 0, 169 in mode 1, and 170 in mode 2. The new n-Lambda channel is
zero in legacy mode and contributes to profiles and luminosities in modes
1 and 2. A pre-existing bounds warning in `heating.f:134` remains.

The default master file currently uses EOS-400, a 2.10-solar-mass profile,
and disabled pairing. Full cooling runs check software integration, not
scientific convergence or correctness of all older microphysics. Other
pairing configurations require separate validation. The mass convention
is not propagated to the older heat-capacity or transport routines.
The numerical emissivity table described by the note would allow a
stronger point-by-point reference comparison. Its rate columns are in
units of 1e26*T9**6 erg cm^-3 s^-1; divide kernel outputs by this scale.

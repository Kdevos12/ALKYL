# Claim kinds and their payloads

Run `alkyl kinds` for the live list and `alkyl relations` for the relations.
Every check returns `verified`, `refuted` or `unchecked`, with a `checker`
name, a `detail` line, and a `residual` and `tolerance` where a number was
compared.

## structure

Does a SMILES string or formula denote a real species?

```bash
alkyl structure "CC(=O)Oc1ccccc1C(=O)O" --smiles --expected-formula C9H8O4
alkyl structure "Ca3(PO4)2"
```

Payload: `smiles` or `formula`, optional `notation` (`auto`/`smiles`/`formula`)
and `expected_formula`. With RDKit it returns the canonical SMILES, the
formula, the InChIKey, the formal charge and both masses. Without RDKit a
SMILES string is `unchecked`; formulas still work, with the standing caveat
that a formula says nothing about connectivity.

Formula notation: nested groups `Ca3(PO4)2`, hydrates `CuSO4.5H2O`, charges
`SO4 2-`, `[Fe(CN)6]3-`, `Fe3+`. Write `SO4 2-` or `[SO4]2-` rather than
`SO42-`, which no convention resolves.

## identity

Are two representations the same species?

```bash
alkyl check --kind identity --set a="CCO" --set b="OCC"
```

InChIKey comparison with RDKit. With formulas alone the check can refute a
different composition but reports `unchecked` on a match, because isomers share
a formula — the honest answer, not a false pass.

## reaction_balance / reaction_balanced_form

```bash
alkyl balance "CH4 + 2 O2 -> CO2 + 2 H2O"
alkyl balance "C3H8 + O2 -> CO2 + H2O" --solve
```

Arrows: `->`, `=>`, `>>`, `=`, `→`, `⇌`. Separate species with ` + ` (spaces
included, so charges stay readable). Species may be formulas or SMILES.
A refuted balance reports the per-element difference and, when one exists, the
coefficients that would fix it, solved exactly over the rationals. `--solve`
returns None rather than a guess when the skeleton admits no single positive
integer solution — usually a missing species.

## formula_mass

```bash
alkyl mass C9H8O4 --expect "180.16 g/mol"
alkyl mass C9H8O4 --mass-type monoisotopic
```

Element data comes from RDKit when present, otherwise from the kernel's table;
an element in neither yields `unchecked`, never an invented mass.

## exact_mass_ion

Mass spectrometry: `formula`, `adduct` (`[M+H]+`, `[M+Na]+`, `[M+K]+`,
`[M+NH4]+`, `[M-H]-`, `[M]+`, `[M]-`, `[M+2H]2+`, `[M-2H]2-`), optional `mz`
and `tolerance_ppm` (default 10). The electron mass is subtracted, which
matters at high resolution. Omit `mz` to derive the theoretical value.

## relation

```bash
alkyl relation gibbs dH="-45 kJ/mol" dS="-41.9 J/(mol*K)" T="298.15 K"
alkyl relation equilibrium K=1e6            # T defaults to 298.15 K
alkyl relation arrhenius k="1.2e-3 s^-1" A="1e13 s^-1" Ea="95 kJ/mol" T="310 K"
```

Give every symbol and the kernel checks the equation; leave exactly one out and
it derives that one and marks it `derived`. A unit of the wrong dimension is
**refuted**, not converted: `dS` in `kJ/mol` fails because entropy is not an
energy. Default relative tolerance 1%, set with `--tolerance`.

| Relation | Equation |
|---|---|
| `gibbs` | ΔG = ΔH − T·ΔS |
| `equilibrium` | ΔG° = −RT·ln K |
| `vant_hoff` | ln(K₂/K₁) = −(ΔH/R)(1/T₂ − 1/T₁) |
| `hess` | Σ steps = overall (pass `--steps` repeatedly) |
| `nernst` | E = E° − (RT/nF)·ln Q |
| `arrhenius` | k = A·exp(−Ea/RT) |
| `eyring` | k = (k_B T/h)·exp(−ΔG‡/RT) |
| `half_life_first_order` | t½ = ln2/k |
| `residence_time` | τ = 1/k_off |
| `kd_from_rates` | K_D = k_off/k_on |
| `cheng_prusoff` | K_i = IC50/(1 + [S]/K_m) |
| `henderson_hasselbalch` | pH = pK_a + log₁₀([A⁻]/[HA]) |
| `pic50` | pIC50 = −log₁₀(IC50 in mol/L) |
| `beer_lambert` | A = ε·l·c |
| `dilution` | c₁V₁ = c₂V₂ |
| `ideal_gas` | PV = nRT |
| `molarity` | c = n/V |
| `moles_from_mass` | n = m/M |
| `vibrational_dof` | modes = 3N − 6, or 3N − 5 if `linear` |
| `ligand_efficiency` | LE = 1.37·pIC50/HAC |
| `lipophilic_efficiency` | LipE = pIC50 − logP |

Units are parsed, not assumed: `kJ/mol`, `kcal mol-1`, `kJ·mol⁻¹`, `hartree`,
`eV`, `cm^-1`, `J/(mol*K)`, `eu`, `K`, `°C`, `M`, `µM`, `s^-1`, `M^-1*s^-1`,
`bar`, `Å`. An unknown unit is an error, never a guess.

## bounds

```bash
alkyl check --kind bounds --set property=yield --set value="112 %"
```

Hard physical limits only — yields and excesses on [0, 100]%, fractions and
QED on [0, 1], concentrations, masses, rate constants, KD, IC50 and half-lives
non-negative, temperature above absolute zero. Unusual-but-possible values pass:
the kernel does not hold opinions about what is plausible.

## stoichiometry_yield

```bash
alkyl check --kind stoichiometry_yield --payload '{
  "reaction": "C7H6O3 + C4H6O3 -> C9H8O4 + C2H4O2",
  "amounts": {"C7H6O3": "2.0 g", "C4H6O3": "5.0 g"},
  "product": "C9H8O4",
  "obtained": "2.1 g"
}'
```

Finds the limiting reagent from the balanced coefficients, converts masses to
moles through the formula weights, and refutes any yield above theory. Omit
`obtained` for the theoretical yield alone.

## citation_format

```bash
alkyl check --kind citation_format --set identifier="10.1021/jacs.1c00001"
```

DOI, PDB, ChEMBL, PubChem, CAS (check digit included), UniProt and arXiv.
Syntax only: a well-formed DOI can still point at nothing, so resolve it over
the network and record that as a separate claim when it matters.

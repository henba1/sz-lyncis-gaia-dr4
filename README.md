# SZ Lyncis: Gaia DR4 does not support a neutron star companion

Data and code for the check of a published neutron star candidate. Short version with an interactive chart: [skydex.org/sz-lyncis-companion-gaia-dr4-mass](https://skydex.org/sz-lyncis-companion-gaia-dr4-mass).

**The claim that is tested:** Li, Zhu and Liao, *SZ Lyncis: A Non-Accreting Neutron Star–δ Scuti Binary Candidate Discovered via Dynamics and Asteroseismology*, [arXiv:2407.00360](https://arxiv.org/abs/2407.00360), version 4 of 25 March 2026, not refereed.

**Status:** not peer reviewed. The code, the analysis, and the text were produced with Claude Code (Anthropic) under the direction of Hendrik Baacke.

## Result

SZ Lyn is a pulsating star with an unseen companion on an orbit of 3.2 years. The velocities of the star fix only a combination of the companion's mass and the tilt of the orbit, the mass function:

M₂³ sin³(i) / (M₁ + M₂)² = 0.100 solar masses

M₁ is the mass of the pulsating star, M₂ that of the companion, and i the tilt (90° = seen edge-on). The smaller the tilt, the heavier the companion must be.

| | Preprint | This check |
|---|---|---|
| Tilt | 38.67 ± 0.29° | 85.86 ± 0.33° (Gaia DR4), 85.7° (own fit) |
| χ² of the 62 Gaia visits at that tilt (computed here) | about 8,500 | 50 |
| Companion mass, from velocities, for M₁ = 1.83 | 1.76 | 0.91 |
| Companion mass, from pulsation timing, for M₁ = 1.83 | 2.07 | 0.91 to 1.04 |

The lightest well-measured neutron stars have about 1.17 solar masses. The companion can be a white dwarf, a main-sequence star, or a close pair of fainter stars.

## The preprint, claim by claim

| Preprint | Check |
|---|---|
| The tilt is 38.67 ± 0.29°, "from the astrometric data of Gaia and Hipparcos" | The caption of its Figure 2 states that the authors had no Gaia positions, only predicted observing times. The positions published in DR4 exclude this tilt. |
| 1.76 solar masses from velocities | We get the same value from its numbers and its tilt. With the DR4 tilt they give 0.92 (0.91 from its listed orbital elements). |
| 2.07 solar masses from pulsation timing | Its formula gives 2.03 for M₁ = 1.83. With the DR4 tilt it gives 1.04. Its timing amplitude (1.13 au) is also larger than in Gaia and TESS photometry (1.01 ± 0.02 au). We do not fully know why; its model has no slow change of the pulsation period, which earlier studies found. |
| Above the Chandrasekhar limit, so not a white dwarf | No longer holds at 0.91 or 1.04 solar masses. |
| No white dwarf absorption lines in the spectrum | Not tested here. A white dwarf would be far fainter than the pulsating star, so this does not exclude one. |
| The mass function and the spectral energy distribution exclude any luminous companion | The first argument uses the high mass. A main-sequence star of 0.9 solar masses would add only 2 to 3% of the light in G. Our limit is about 2% (95%), which slightly disfavors such a star but does not exclude it. |
| M₁ = 1.83 solar masses, from asteroseismology | Not tested. The result does not depend on it: for M₁ from 1.57 to 2.0 the companion has 0.84 to 0.96. |

The most favorable case for a neutron star is the preprint's timing value plus 3σ with M₁ = 2.0. With the DR4 tilt, it gives 1.13 solar masses. A companion of 1.17 would need M₁ = 2.8 with the velocities.

The authors call the object a candidate and name Gaia DR4 as the data that can refine the tilt. This is that check.

## Reproduce it

```bash
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
python tilt_and_mass.py      # tilt, masses, chart (half a minute)
```

Run the scripts from this folder. The outputs we got are in `results/`.

| Script | What it does |
|---|---|
| `tilt_and_mass.py` | Fits the 62 Gaia visits, freely and at fixed tilts; companion masses |
| `robustness.py` | Leaves out thirds of the data; tries the preprint's tilt with period and eccentricity almost free (χ² stays above 2,500) |
| `velocities.py` | Gaia's own 27 velocities: amplitude 9.2 ± 0.3 km/s, predicted 9.3 |
| `timing.py` | Size of the orbit from the delay of the pulsation, in Gaia and TESS photometry (a few minutes) |
| `light_limit.py` | How much light can come from the companion |
| `reduce_positions.py` | How `data/gaia_visits.csv` was made; needs [gaiamock](https://github.com/kareemelbadry/gaiamock) |

`data/` holds the public Gaia DR4 rows and epoch data of source 929015208675675520, and TESS light curves of TIC 192939152 (sectors 20, 47, 60).

## What is not new here

The DR4 orbit was public before: in DR4 itself, in [OpenOrbit](https://arxiv.org/abs/2612.30798) (tilt 85.74 ± 0.27°) and in [GAMS](https://arxiv.org/abs/2612.15890). Papers from the 1980s already gave a companion of about 0.8 to 1.2 solar masses. New is the comparison with the neutron star claim. We found no earlier one in arXiv, Zenodo and OpenAlex as of 29 December 2026.

## Licence and credits

Code: MIT ([`LICENSE-CODE`](LICENSE-CODE)). Text and result tables: CC BY 4.0 ([`LICENSE`](LICENSE)). Please also cite the sources of the data: ESA Gaia DR4, processed by DPAC (<https://www.cosmos.esa.int/gaia>), and NASA TESS, from MAST.

Errors and questions: please open an issue.

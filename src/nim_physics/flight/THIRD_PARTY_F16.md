# Third-party F-16 numerical data

`src/nim_physics/flight/f16_data.nim` and `tests/fixtures/f16_dave_check_cases.csv` contain third-party numerical data. Those numerical values were not originally authored under the MIT license and are separate from the original Nim code, which is covered by this repository's MIT license. No relicensing of the third-party data is claimed.

| Source | Authors | URL | Revision | SHA-256 | Data or information used | License / provenance |
|---|---|---|---|---|---|---|
| NASA TP-1538, *Simulator Study of Stall/Post-Stall Characteristics of a Fighter Airplane with Relaxed Longitudinal Static Stability* | L. T. Nguyen, M. E. Ogburn, W. P. Gilbert, K. S. Kibler, P. W. Brown, P. L. Deal | https://ntrs.nasa.gov/citations/19800005879 ; copy: https://archive.org/details/NASA_NTRS_Archive_19800005879 | December 1979 | `aae0ece64474291368c0b4c816d3ab327c6100329e6eb030c2f4545d0913feb3` | Mass, inertia, geometry, engine momentum, control limits | US government work (17 U.S.C. §105) |
| NASA/TM-2003-212145, *A Collection of Nonlinear Aircraft Simulations in MATLAB* | F. R. Garza, E. A. Morelli | https://ntrs.nasa.gov/citations/20030013626 ; copy: https://archive.org/details/NASA_NTRS_Archive_20030013626 | January 2003 | `df7eb1a40f18c5d025de7759c4c227a36c283b8522f89dd9bed5c7d6b6aaedc9` | Description of the reduced aircraft and engine model | US government work (17 U.S.C. §105) |
| *Aircraft Control and Simulation*, Wiley | B. L. Stevens, F. L. Lewis | — | 1992 | Not available | Original reduced model, known here through the Caltech, DAVE-ML and Garza descriptions; the book itself was not consulted | Copyrighted publication; no explicit license verified |
| Caltech F-16 model, `f16_deq.f` and `f16_massprop.m` | Caltech / Richard Murray | https://www.cds.caltech.edu/~murray/projects/afosr95-vehicles/models/f16/ | Last modified 1995-12-30 | `f16_deq.f`: `06f744f56d132d01230677ea5418be1e9156f80fb69e8cca5ab87aca19b0bbed`; `f16_massprop.m`: `0bb1e6b0e10562c9a2442b29c228d39bb20bee68e59d3deba011147314fa112c` | 18 aerodynamic tables and 3 engine thrust tables; model equations | No explicit license found |
| MATLAB F-16 model | Eugene A. Morelli | https://daveml.org/examples/F16_aero.html | 2000 | Not separately available | Adaptation underlying the DAVE-ML model | "Copyright (C) 2000 Eugene A. Morelli"; no explicit license found |
| DAVE-ML *F-16 Subsonic Aerodynamics Model (a la Garza)* | Bruce Jackson, NASA Langley | https://daveml.org/examples/F16_aero.dml | Mod K, 2011-01-28 | `6da3fad6192ebf2bd16170c379890df5db03e67a00e9bbdd1b58646803491e73` | Cross-check of aerodynamic tables and 17 numerical check cases | No explicit license found; embeds the Morelli copyright notice |
| U.S. Standard Atmosphere, 1976, NOAA-S/T 76-1562 | NOAA, NASA, USAF | https://ntrs.nasa.gov/citations/19770009539 ; copy: https://archive.org/details/NASA_NTRS_Archive_19770009539 | October 1976 | Text copy: `c7b12d7f8825ba388a0d466738652c7ff43c52154994c94b94171a45c2c9a48f` | Atmosphere model and validation values | US government work (17 U.S.C. §105) |

The use of the reduced tables is an engineering decision, not a license grant or legal advice. The selection of tables may itself be protected as a compilation, and that residual risk remains. Treatment outside the United States was not researched.

The equations were rewritten independently in Nim. No third-party Fortran, MATLAB, XML, or GPL source files are included. No endorsement by NASA, Caltech, or the authors is implied.

## Removal or replacement

If a rights holder objects, or if completely unencumbered data is required, remove or replace the numerical data in `src/nim_physics/flight/f16_data.nim` and the related check cases in `tests/fixtures/f16_dave_check_cases.csv`. A replacement can be digitized directly from NASA TP-1538. Update this file and the `DataProvenance` records, then revalidate the atmosphere, engine, aerodynamic, trim, and flight tests; data digitized from TP-1538 should not be expected to reproduce the reduced-model trim values exactly.

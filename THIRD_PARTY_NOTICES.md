# Third-party notices

The root `LICENSE` (NoClaude BY-NC-SA 4.0, `LicenseRef-NoClaude-BY-NC-SA-4.0`) covers only the original contributions of its licensor. The material listed below is not covered by it and keeps its own terms. Where a folder holds a `LICENSE*`, `SOURCE*` or `readme*` file, that file states the origin and terms of the material next to it.

루트 `LICENSE`는 라이선스 제공자 본인이 만든 부분에만 적용됩니다. 아래 제3자 자료는 각자의 원래 라이선스를 따릅니다.

## Code

| Material | Location | Terms |
|---|---|---|
| Thin-plate spline / BLAS routines (David Kincaid, Fred Krogh; FORTRAN90 version by John Burkardt) | `legacy_fortran/src/TPS_lib.f90`, `TPS_test.f90`, `Thin_plate_spline.f90` | GNU LGPL, as stated in each routine's header |

## Models and reference data in `validation/`

| Material | Location | Terms |
|---|---|---|
| pyNastran example models (Steven Doyle) | `validation/01_modal_fe_vs_nastran/input/` (fmondsp glider and others), `validation/43_trim_ha200ad_aerobeam_nx/input/`, `validation/45_trim_complex_bwb_sol144/input/`, `validation/input_reselection_2026-12-11/sources/nastran_public/` | BSD 3-Clause: `LICENSE_pyNastran_BSD3.md`, `LICENSE_pyNastran.md`, `LICENSE.md` |
| NASTRAN_CoFE cases (Anthony Ricciardi) | `validation/03_static_stress_fe_vs_nastran/input/` | MIT: `input/sources/LICENSE_CoFE_MIT.txt` |
| DLR Loads Kernel DC-3 model (Deutsches Zentrum für Luft- und Raumfahrt e.V.) | `validation/input_reselection_2026-12-11/sources/dc3_loadskernel/` | BSD 3-Clause: `LICENSE` |
| Delft Pazy wing FE model (4TU.ResearchData) | `validation/02_modal_pazy_gvt/input/delft_pazy/`, `validation/46_static_aeroelastic_wing_experiment/input/reference_data/` | terms of the original dataset: see `readme_4TU.txt` |
| MSC / Simcenter Nastran output listings (`*.f06`) and handbook example decks | reference files in `validation/*/input/` | the output and example decks belong to their software vendors and the parties named in their `SOURCE*` files; they are included only as comparison references |
| Numbers and digitised curves from published reports and theses (NASA, AGARD, DLR, AIAA, university theses, ...) | `validation/*/input/reference_*`, `SOURCE*` files | the sources remain the property of their authors and publishers; the files cite them by page, table or figure |


The source documents themselves (reports, papers, manuals, slides) are not redistributed here. Paths such as `validation/gui_2026-12-10/sources/...` or `validation/ppt_2026-12-10/sources/...` in the reference files name the local copy that was used; obtain the document from the publisher named in the citation. Private or licence-restricted data (`validation/muav/`, the mAEWing2 Nastran model) are not part of this repository either; see `.gitignore`.

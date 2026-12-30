# SOURCE

Main source of this case (data only, no FLAAP run yet):

- M. Aydin, "Freeplay Induced Limit Cycle Oscillation Prediction by Using Equivalent Stiffness Methodology", MSc thesis, Middle East Technical University, 2023-12-11.
- Landing page: https://open.metu.edu.tr/handle/11511/107770
- File: https://open.metu.edu.tr/bitstream/handle/11511/107770/Murat_Aydin_Masters_Thesis.pdf
- SHA-256: 7e5d71e09dcf207b5743fab6bbe725640d2fb6ed7ad01417f597eb5faf0c05ac
- Licence: not stated on the landing page (open-access repository). Only extracted numbers and two digitised curves are stored here, not the PDF.
- Downloaded copy: `validation/research/run_2026-12-16/freeplay3d_search/dl/metu/f.pdf` (read with `python -I`).
- Pages used: printed 37-46 (PDF 61-70), Section 3.2.2, Tables 3.1-3.5, Figures 3.16, 3.17, 3.20, 3.21.

Digitised curves: `input/digitized/metu_p69_*.csv` (Fig 3.20, M 0.678) and `metu_p70_*.csv` (Fig 3.21, M 0.954), script `digitize_metu_fig320_321.py`
(axes frames from the plot box of the embedded raster, curve = colour-mask centre per pixel column; legend box masked).

Other documents read during the search (scratch only, SHA-256 in `validation/research/run_2026-12-16/freeplay3d_search/dl/*/f.pdf`):

| id | document | URL | SHA-256 |
|---|---|---|---|
| uw | Rishel, MSc thesis, Univ. Washington 2015 | https://digital.lib.washington.edu/researchworks/bitstreams/29b3e599-3314-4b01-aa52-3f1a345b2b67/download | 06e94d958bdb056c7470cc1b76753995ed3b6f22eac70178a61b16618df374c0 |
| ai23 | Ai et al., Aerospace 2023, 10, 434 (CC BY) | https://www.mdpi.com/2226-4310/10/5/434/pdf | 3a6006fc003e7da08a623eef03770fb522b77e2e348c3e9905fd66f4887c8839 |
| icas24 | Ai et al., ICAS 2024 paper 0728 | https://www.icas.org/icas_archive/icas2024/data/papers/icas2024_0728_paper.pdf | 5dc7047b169d45a18cc6d44fa3b8673c5242174d2a16c1aba5edc5fc5ad5a3d2 |
| usp | Vasconcellos et al. (typical section, already case 70) | https://repositorio.usp.br/bitstreams/d072d3a5-ce83-4312-a0f8-fb7b14f1ca94 | 06430eb3903e58220f88c25afbc037f3a299488d32b5068ab1827850c6b7e1ba |
| livne | Paltera, Tuttle, Livne, UW/JAMS 2010 progress report | https://www.amtas.washington.edu/wordpress/wp-content/uploads/2022/05/pap21-Livne.pdf | a81a2a65523276ccd5ec551afbcc74a92786d45e34f1299df00f8308f2bd4e1a |
| arx | Verstraelen et al., arXiv 1705.07724 | https://arxiv.org/pdf/1705.07724 | d07fe83840dcfdfa1790479fcd4a7aa217f73bb3eb3a024d7248efc59230904c |
| icas22 | ICAS 2024 review on freeplay aeroelastic analysis (paper 0922) | https://www.icas.org/icas_archive/icas2024/data/papers/icas2024_0922_paper.pdf | 695c202a7075c57be65e7304bb3aae483c9de26743a902b92b0fde19778e7fbe |

Not obtainable (server returned an HTML bot-check or 403, so nothing was read): Polimi Fonzi/Ricci/Dowell test-bed paper (re.public.polimi.it ...FONZN01-23.pdf), Polimi doctoral thesis on control-surface freeplay (politesi.polimi.it), NATO RTO-MP-AVT-152 paper 18 (Luber), Hindawi IJAE 2022 5195030 (Sun et al.), Tang and Dowell MIT-2005 wing/store paper (flair.monash.edu, request rejected).

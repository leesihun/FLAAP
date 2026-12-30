# FLAAP Studio

로컬 브라우저 GUI for FLAAP. It lets you build or edit a configuration, validate it, run it, and look at every `output/*` result. It runs fully offline: standard-library Python plus vanilla JS ES modules, with no CDN and no external packages.

## Start / 실행

```
python studio/start_studio.py                 # http://127.0.0.1:8765 를 브라우저로 엽니다
python studio/start_studio.py --port 9000 --no-browser
```

The server binds to `127.0.0.1` only. Press Ctrl+C to stop it. It never modifies `flaap/` or `configs/`.

- Studio runs write their config to `studio_runs/<name>/config_<name>.txt`.
- Their results go to `output/studio_<name>/`.

## Workflow (steps) / 작업 순서

새 케이스는 **Job**에서 열립니다. 먼저 해석 종류와 방법을 고르고 **Next: Structure**로 넘어갑니다. 기존 FE 모델은 3D 화면에 끌어다 놓거나 **Browse…**로 불러옵니다. 직접 그리려면 화면 가운데 **Sketch a plate**를 누르고 2D 평면도에서 대각선으로 드래그하세요. 후퇴각과 테이퍼가 있는 날개는 **Trace outline**으로 루트 앞전 → 루트 뒷전 → 팁 앞전 → 팁 뒷전을 찍습니다. 치수선을 클릭하면 정확한 값을 입력할 수 있습니다. 이후 단계는 고른 해석에 필요한 것만 이어집니다.

The Job page has one card per **task** (what is computed): Modal, Flutter, Static aero, Gust, Trim, Maneuver, ASE, Whirl flutter, Transient loads, Unsteady aero. The cards and the **method** picker beside them come from `/api/models` (`specs.TASKS`), so a new route or mode appears without a Studio change (e.g. Flutter: PK / K / p / g / TSD / UVLM / freeplay LCO; Whirl: rotor axis forward / upward; Transient: applied forces / store ejection). Steps the job does not need are hidden from the tab bar and the flow list, and the remaining ones are numbered in order (modal: Job → Structure → Modal settings → Run → Results; whirl, freeplay, ASE: Job → Plant or Rotor → Run → Results). The conditions form opens the keys the method needs first ("Main settings") and shows only the keys the chosen mode reads; keys of another route are parked and restored when you switch back.

The top tabs and Next / Back follow the case workflow (Job → Structure → Aero geometry → …). Existing step URLs still work, including `#model` for Structure and `#results/<run>/<view>` for a result. Use **Open case…** to load an existing configuration.

구조와 공력 탭은 작업 중인 선택 항목과 도면 시점을 각각 기억합니다. 브라우저의 뒤로·앞으로 버튼으로도 단계를 이동할 수 있습니다. 같은 탭을 새로고침하면 브라우저의 세션 저장소에서 편집한 설정과 실행 이름을 복원합니다. 실행 중이던 해석은 같은 작업의 로그에 다시 연결합니다.

1. **Job** chooses the analysis and method. **Structure** of a new case has no structure yet and offers three starts: **Import an FE file**, **Draw a plate**, or a **Built-in example** (Goland, AGARD 445.6, demo aircraft, ...). An example also fills the conditions from its shipped config (a note names the file; *Clear them* removes them). The steps after it stay blocked, with a link back, until a structure is chosen. Drop FE files onto the drawing or choose **Browse…**. The file formats offered come from the server's structure list (`specs`), including the import formats (`unv`, `nastran_pch`, `nastran_op2`, `abaqus`, `modal_txt`). An FE file without a unit system blocks Run until the units are chosen in the units card. An `.f06` without the GRID echo (`ECHO = NONE`) needs its bulk data: drop the `.bdf` / `.dat` together with it, or keep it next to the `.f06` under the same name. **Draw plate** switches to an editable plate in 2D: set span, root and tip chords, sweep, material and clamp in the inspector, and expand the coordinate fields to place the root and tip precisely. **Use preset** picks a built-in model. Studio detects supported formats and reads the model into the 3D view. Companion files such as a CalculiX `.frd` and `.dat` can be dropped together. Expand the orientation or translation controls to align imported geometry.
2. Structure keys that only matter for special cases (plate *Advanced*) are folded. The plant of an ASE / freeplay typical-section job shows a live **Typical section** sketch (chord, elastic axis, hinge, c.g., flap, the three springs with their frequencies) beside the **Section parameters** form; the sketch follows each keystroke and warns when the hinge is not aft of the elastic axis. The freeplay conditions form repeats a small sketch with the hinge gap (±δ0, drawn enlarged).
3. **Aero geometry**: for an imported FE structure without `surfaceN`, the solver generates the aero planform from the structural nodes; Studio shows it (green, "from structure") as soon as the structure is read. **Generate aero panels from structure** turns it into editable `surfaceN` keys. Surfaces are edited by **coordinates** (root and tip leading-edge x, y, z and chord); span / chord / sweep / taper editing is under a fold-out. Sketch lifting surfaces, controls and stations in 2D, or switch to **3D** to rotate, pick a handle and drag along x / y / z (arrows) to fix z differences. A height card sets root / tip z numerically (*Level tip with root*). The surface inspector shows the planform numbers flaap computes (area, span, aspect ratio, taper, MAC, sweep; same basis as `geometry.<surface>` in results.txt) and a **Jig shape** editor for incidence, twist and camber (root / tip, written back in the config grammar of `surfaceN`); routes that read the jig shape say so. *Move everything* shifts structure, aero surfaces and stations together. Symmetry is set here.
4. **Aero panels** (the step is named for what is done; the method is a chip beside the title, e.g. *DLM*, *auto → ZONA7 supersonic panels*, *Mach box*): panel and method keys, panel counts per surface (*Refine / Coarsen*), a 3D view of the real DLM boxes (colour by surface / aspect ratio / chord / controls, control points, image half), and **Checks** (chord vs wavelength, aspect ratio, Mach vs method, z levels, dihedral, symmetry).
5. **Interpolation**: spline type, a 3D view of structure nodes and panels together (distance colouring, links to nearest node, deformed mode shapes) and **Checks** (node count, model type, distance to nearest node, panels outside the footprint, mode amplitude interpolated vs structural). Data come from `/api/preview`, which builds the real case on the server.
6. **Conditions** (named after the task: Flight conditions, Gust conditions, Trim conditions, Load case, Control loop, Rotor, nacelle and flight, ...): the `model`/`mode` route form generated from `/api/models`, with its essential keys open first. Flight keys use From / To / Points for a sweep and either an ISA altitude or a density. Choice lists (e.g. `aero_method`, including `zona7` for supersonic panels) are read from the validators in `specs`, and multi-value keys such as `export` are tick lists. Indexed records of a route (`loadN` / `storeN` of the transient route, from `transient_spec`) are edited as rows (*+ Load*, *+ Store*), one card per record. An invalid field is marked red with its message. Every field shows a readable label with its unit and one helper line (the full description is in the tooltip); the *Config keys* toggle (top right on every step, remembered) shows the raw key names. Indexed keys without their own editor (e.g. `variationN` of a parametric flutter study) are grouped as rows and labelled from the formats in `/api/models`. `aero_method auto` above Mach 1 resolves to `zona7`, as flaap does (notice CFG-AUTO-001); the panel checks and the Run verdict treat it so instead of flagging the Mach number.
7. **Run** shows a verdict (*Ready to run*, *Can run, N item(s) to review*, *Not ready*), the readiness checklist per step, config, diagnostics and run log. Click a checklist item to go to the field. Case title and run name are filled from the job and structure when left empty; an existing run of the same name is overwritten only after a confirm. Use **Open results** when the run finishes.
8. **Results**: see below.

## Planform editor / 평면도 편집기

- Orientation is always visible: an **inflow** arrow and pill (inflow comes from the left, +x), the x/y/z axis triad, the symmetry plane (y = 0) with its label, and a banner when the structure orientation is changed. Preset structures appear as grey ghost surfaces drawn with the chosen orientation.
- The drawing palette and the on-canvas prompt show which point to place next.
- **Select** (V): drag green squares to reshape the corners, orange dots for span (tip edge) and sweep (leading edge), or the body to move. **Click an orange dimension label** (root chord, tip chord, span, LE sweep) and type an exact value; Enter applies, Esc cancels.
- **Sketch wing / Sketch plate** (S): drag from the root leading edge to the tip trailing edge, or click the two corners. A live label shows chord x span while you drag. Snap and the snap spacing are in the toolbar above the canvas.
- **Trace outline** (T) places the root leading edge, root trailing edge, tip leading edge and tip trailing edge in four clicks. Each trailing edge stays on the chord line. Press Esc to discard an unfinished outline.
- **Control** (C): drag a box inside a wing; the span range becomes `eta0`/`eta1` and the front edge becomes the hinge `x/c`.
- **Station** (M) adds a monitor station; **F** fits the view; **Del** deletes the selection; **Ctrl+Z** undoes a completed edit and **Ctrl+Shift+Z** redoes it.
- Ghost surfaces can be converted to editable `surfaceN` keys.
- Each step remembers its own panel widths and visibility. Drag a divider or focus it and use the arrow keys. Double-click a divider to restore its default size, or use the reset button to restore the layout for the current step. On narrow screens the side panels open over the drawing. Results also has a toggle and a height adjustment for the log.
- The Analysis step shows the flight conditions first and the other groups beside them; each row has a friendly label (the config key appears below it with *Config keys*), and the full description in its tooltip.
- Messages (toasts) appear one at a time at the top right under the header, so they never cover a field or Next / Run, and disappear by themselves.
- **+ Surface** on a plate or preset case starts from the planform that is already there (it becomes an editable surface); an info card on the Aero tab says so. Idle hints fade after a few seconds.
- The *Run* step has the *Config* text (**Edit** to change it by hand; the form follows), *Diagnostics* (click a row to jump to the line) and the *Run log*.

## Parameter study / 여러 값으로 반복 계산

The *Parameter study* card of the **Run** step repeats the case for several values of one or two settings.

1. **Vary a setting…**, then search for the setting by its name (thickness, Mach number, flap gain, structure file, …). Only settings the chosen analysis reads are offered, with their present value.
2. Type the values (`0.002, 0.003, 0.004`), or a range as `0:0.5:6` (six values from 0 to 0.5). Settings with choices show their choices, file settings have **Add files…**.
3. Optional: **+ Second setting** runs every combination. The Run button names the number of runs, and values the case refuses are listed before the start.

The Results step then compares the runs: one chart per result (value against the first setting, one line per value of the second), a table with every run, CSV export and a link to each run with its own figures. **Edit and re-run** on one of the runs opens it as a case of its own.

(실행 단계의 *Parameter study* 카드에서 바꿀 설정과 값을 고르면 값마다 한 번씩 계산하고, 결과 단계에서 그래프와 표로 비교합니다.)

## Results tab

Pick a run on the left. The list is newest first and grouped into *This session* (runs finished since this browser tab opened Studio), *Today* and *Earlier*; each item shows its task · method and time, and a failed run has a red edge and a *failed* chip. The filter matches the run name, case title, task, method and date. A view appears only when the run has the files it needs.

### Station envelopes and simultaneous loads

In a discrete gust or maneuver case, add stations and turn on `loads_output`. To save structural load decks, use an FE mass model with `critical_load_sets true` and `loads_hull_sets true`. For multiple gust lengths also set `loads_all_gradients true`.

Open **Results > Loads**. Select compatible runs under **Source runs** and choose **Rebuild**. Each envelope keeps a single station, recovery method, load basis and cut definition. A saved snapshot contains the original vectors. Rebuild after rerunning a source. Switching components reuses the current database.

1. Select the axes, coefficient and extreme. The dashed line marks the governing value. Choose a vertex or type its number to inspect simultaneous samples from all stations and methods.
2. Expand **Combine loads across stations** for an arbitrary linear combination. Pick force or moment as the output unit. Enter the coefficient of each term in the displayed unit. Search scans every saved time sample, including interior points of the displayed envelope.
3. **Sample CSV** exports the selected instant. **Nodal deck** downloads the external forces and moments when a deck exists for that instant. These include inertia. Internal section resultants depend on the chosen recovery method.
4. **Vertices CSV** and **SQLite** export all grouped cases. Session snapshots are temporary. Studio retains the four most recent snapshots on the local server.

### Load survey, element stresses, worst gust and actuator limits

| Run | What the Summary shows |
|---|---|
| Trim, *Load survey* | V-n diagram of each altitude, the critical case of each load, spanwise loads of a chosen case with the max / min of all cases, the flight-case table. With element stresses: the stress picture of the case with the largest stress |
| Trim with *element stresses* | the finite element model coloured by stress, the highest elements with their margin of safety |
| Gust, *Worst gust of each load (matched filter)* | the gust that maximises the chosen load and the loads it causes, the largest loads, the loads at the same instant |
| ASE gust load alleviation / command response with actuator limits | share of the time at the limit, curves with and without the limits, the deflection of the control |

**Forms.** The load survey has a table of flight cases: type the rows, or copy cells from a spreadsheet and paste them into the first cell. *Applied forces* (thrust, drag, stores) and *Control schedules* (deflection against alpha, Mach, q or EAS) have their own row editors under Trim. The load of a trim constraint and the loads of the matched filter are picked from the stations of the case.

A failed run opens on a *Run failed* card with the last error line and **Open log** (it shows no result tiles). Values that are not finite numbers (NaN, ±inf in a result file) are sent as `null` by the server (`finite_json`, strict JSON) and shown as "–".

| View | Source files |
|---|---|
| Summary | `results.txt`: stat tiles with plain names and units, tables with unit headers, flattened summary, artifact list |
| Modes 3D | `modes.txt` (+ `aero_mesh.txt`, `aero_h`): animated mode shapes, orbit/zoom/pan, amplitude, mirror |
| ΔCp | `cp.txt` + `aero_mesh.txt`: Re/Im/\|ΔCp\| per k and per mode, diverging colour bar |
| Flutter | every `flutter_*.txt` (globbed, not hard-coded): method selector, linked V-g / V-f plots, damping crossings of all methods, x axis TAS / EAS / altitude |
| Time | `timehist_*.txt`: small multiples grouped by name prefix, series toggles |
| Curves | `curves_*.txt`: log x/y toggles, grouped small multiples; flutter read-off / boundary-versus-Mach / parameter-variation curves get one chart per quantity with units and plain series names |
| TSD | `tsd_steady.txt`: chordwise Cp per station, planform Cp map, convergence |
| Figures | `figures/*.png` gallery (click to enlarge) |
| Files | `*.txt` / `*.csv` text viewer |

Flutter runs: the Summary tiles add EAS, the critical branch (with the coupling pair), the Newton boundary (`flutter_<m>_boundary`; on altitude / pairs sweeps the **matched point** h, Mach, ρ), the **flutter margin** V_f / V_D − 1 in EAS with the required speed, the matched Mach and the most sensitive parameter. Tables: *Structural modes* (frequency, branch name, in use, divergence shape), *Damping crossings* (one table for all methods, branch names from the structural modes), *Flutter boundary (Newton)* (one column per method), mode participation, sensitivity, margin, notices / warnings and the jig shape. The Flutter view uses altitude as x axis on an altitude sweep (TAS / EAS / altitude buttons in the side panel), labels the flutter mark with the matched altitude, draws the margin-factor × V_D line (dashed, EAS mapped onto the current axis) and dashes the V-g / V-f segments whose roots have `k_extrap = 1` (k above `k_valid`, extrapolated GAFs). Summary entries without a special table keep the generic fallback (records → tables, parallel arrays → one table, the rest in the flattened summary).

The page URL tracks the open view. You can link a view directly, e.g. `http://127.0.0.1:8765/#results/flutter_goland_all/flutter`.

## API (JSON)

**GET**
- `/api/health`
- `/api/models`
- `/api/presets`
- `/api/configs`
- `/api/config?path=configs/...`
- `/api/job?id=&since=`
- `/api/jobs`
- `/api/outputs`
- `/api/study_case?path=output/<run>/cases/<case>`: the config of one run of a parameter study
- `/api/file?path=output/...`
  - Only files under `output/` are served, and path traversal is rejected.

**POST**
- `/api/validate` `{text, source}`
- `/api/run` `{text, name, source}`
- `/api/cancel` `{id}`
- `/api/study` `{text, source}`: the settings a parameter study of this case can vary (the planned runs are checked by `/api/validate`)
- `/api/preview` `{text, source}`: builds the real case (structure nodes, mode count, generated planform, DLM boxes, spline data) for the 3D and check views.
- `/api/upload?name=<file name>`: raw file body (`application/octet-stream`), header `X-FLAAP-Studio: 1` required. Saved as `studio_runs/uploads/<sanitised name>` (2 GB limit); returns `{path, name, bytes, folder}`.

## Files

```
studio/start_studio.py      server (stdlib only)
studio/web/index.html       layout
studio/web/css/studio.css   AI-CAE4ALL palette
studio/web/js/              main, api, util, config (parse/generate), editor (planform),
                            model_tab, results_tab, plot (SVG charts), view3d (canvas 3-D), colormap,
                            labels (field labels / units), section_sketch (typical section SVG),
                            study_tab (parameter-study card), study_results (its comparison), result_tiles
```

## GUI walkthrough of the validation cases

`tools/gui_cases/run_case.py <case/walk> ...` drives Studio with Playwright (draw / import files / type inputs / run / open results) for every validation case and saves a screenshot per step; `tools/gui_doc.py` builds the Korean guide `docs/gui_walkthrough/README.md` from them. `python tools/gui_cases/compare_cfg.py` checks that the config Studio generates equals the shipped config.

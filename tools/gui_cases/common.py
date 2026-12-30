"""Rebuild a validation config *through the FLAAP Studio GUI* and photograph every step.

``replay(browser, slug, cfg, ...)`` reads a shipped validation config (``validation/<case>/input/config_*.txt``)
and re-creates the same case in Studio the way a person would:

1. Structure   - pick a preset / draw the plate / drop the FE files (file chooser) / pick the built-in plant
2. Job         - job card, mode, title
3. Aero geometry - sketch the wing on the 2D plan, then type the exact corner coordinates and panel counts
4. DLM panels, Interpolation, Conditions - every remaining key is typed into its own form control
5. Run, Results - run it, open the result views

Keys that have no form control are appended to the Config text of the Run step (and reported in the
walkthrough), so nothing is silently dropped.  Every step is a screenshot with an explanatory text.
"""
from __future__ import annotations

import glob
import os
import re
import sys
import time

from gui_walk import Walk, ROOT

if ROOT not in sys.path:                     # flaap.launcher.specs (task_of) for the job step
    sys.path.insert(0, ROOT)

SKIP = {"model", "mode", "title", "structure", "output_dir", "plots", "verbose"}
IDX = re.compile(r"^(surface|control|station)\d+$")


def parse_cfg(path):
    vals, order = {}, []
    with open(path, encoding="utf-8") as f:
        for ln in f:
            s = ln.strip()
            if not s or s.startswith("%"):
                continue
            s = s.split("#", 1)[0].rstrip()
            if "=" in s.split()[0] if s.split() else False:
                k, v = s.split("=", 1)
            else:
                parts = s.split(None, 1)
                k, v = parts[0], (parts[1] if len(parts) > 1 else "")
            k = k.strip()
            v = v.strip()
            if v.startswith("="):
                v = v[1:].strip()
            vals[k] = v
            order.append(k)
    return vals, order


def _nums(s):
    return [x.strip() for x in s.split(",")]


def _container(w: Walk, key: str):
    """Id of the form container (step) that holds the control of this key, or None."""
    return w.pg.evaluate("""(k) => { const e = document.querySelector('[name="' + k + '"], [data-key="' + k + '"]');
        if (!e) return null; const c = e.closest('#formStructure,#formAero,#formSym,#formSpline,#routeForm,#props');
        return c ? c.id : null; }""", key)


STEP_OF = {"formStructure": "structure", "formAero": "dlm", "formSym": "dlm", "formSpline": "spline", "routeForm": "analysis"}


def _fill(w: Walk, label_sel: str, value):
    loc = w.pg.locator(label_sel)
    for i in range(loc.count()):
        e = loc.nth(i)
        if e.is_visible():
            if not e.is_enabled():      # a field Studio fixes itself (e.g. the flat plate's tip z)
                return True
            e.scroll_into_view_if_needed()
            e.fill(str(value))
            e.press("Tab")
            w.wait(220)
            return True
    return False


PLATE_ROWS = {"thickness": "Thickness", "material": "Material", "plate_nchord": "Shell elements along the chord",
              "plate_nspan": "Shell elements along the span", "clamp": "Clamp"}


def _plate_prop(w: Walk, key, value):
    """Plate inspector rows carry no name=, so they are addressed by their row label."""
    row = w.pg.locator(f'#props .form-row:has(label:text-is("{PLATE_ROWS[key]}"))').first
    if row.count() == 0:
        return False
    row.evaluate("r => { const d = r.closest('details'); if (d) d.open = true; }")   # e.g. 'Clamp line (exact)' fold
    ctl = row.locator("select, input").first
    ctl.scroll_into_view_if_needed()
    if ctl.evaluate("e => e.tagName") == "SELECT":
        try:
            ctl.select_option(str(value))
        except Exception:
            return False
    else:
        ctl.fill(str(value))
        ctl.press("Tab")
    w.wait(220)
    return True


def _plate_fields(w: Walk, vals):
    w.open_details("Root and tip coordinates", root="#props")
    rl = _nums(vals.get("plate_root_le", "0,0,0"))
    tl = _nums(vals.get("plate_tip_le", "0,1,0"))
    for lab, v in zip(("Root leading edge x in metres", "Root leading edge y in metres", "Root leading edge z in metres"), rl):
        _fill(w, f'#props input[aria-label="{lab}"]', v)
    _fill(w, '#props input[aria-label="Root chord in metres"]', vals.get("plate_root_chord", "0.5"))
    for lab, v in zip(("Tip leading edge x in metres", "Tip leading edge y in metres", "Tip leading edge z in metres"), tl):
        _fill(w, f'#props input[aria-label="{lab}"]', v)
    _fill(w, '#props input[aria-label="Tip chord in metres"]', vals.get("plate_tip_chord", vals.get("plate_root_chord", "0.5")))


def _surface_fields(w: Walk, spec):
    p = _nums(spec)
    _fill(w, "#props input >> nth=0", p[0])
    for r, vs in (("Root", p[1:4]), ("Tip", p[5:8])):
        for a, v in zip("xyz", vs):
            _fill(w, f'#props input[aria-label="{r} leading edge {a} in metres"]', v)
    _fill(w, '#props input[aria-label="Root chord in metres"]', p[4])
    _fill(w, '#props input[aria-label="Tip chord in metres"]', p[8])
    if len(p) >= 11:
        _fill(w, '#props .form-row:has(label:text-is("Panels chord")) input', p[9])
        _fill(w, '#props .form-row:has(label:text-is("Panels span")) input', p[10])


def _station_fields(w: Walk, spec):
    """Inspector of a freshly added monitor station: name, point x,y,z and cut-plane axis x,y,z."""
    p = _nums(spec)
    _fill(w, '#props .form-row:has(label:text-matches("^name$", "i")) input', p[0])
    for lab, vs in (("^point x, ?y, ?z", p[1:4]), ("^axis x, ?y, ?z", p[4:7])):   # labels: "Point x, y, z [m]", "Axis x, y, z"
        loc = w.pg.locator(f'#props .form-row:has(label:text-matches("{lab}", "i")) input')
        for i, v in enumerate(vs[:loc.count()]):
            e = loc.nth(i)
            e.fill(str(v))
            e.press("Tab")
            w.wait(200)


def _body_fields(w: Walk, spec) -> bool:
    """Bodies (ZONA6) editor on the panels step: + Body, then name, x_nose, y, z, length, radius, shape of the new card."""
    if w.pg.locator("#bodyEditor").count() == 0:
        return False
    p = [s.strip() for s in str(spec).split(",")]
    w.pg.locator('#bodyEditor button:text-is("+ Body")').click()
    w.wait(500)
    card = lambda: w.pg.locator("#bodyEditor .link-card").last           # the form re-renders after every change
    for f, v in zip(("name", "x_nose", "y", "z", "length", "radius"), p[:6]):
        e = card().locator(f'[data-body-field="{f}"]')
        e.scroll_into_view_if_needed()
        e.fill(v)
        e.press("Tab")
        w.wait(250)
    if len(p) > 6:
        card().locator('[data-body-field="shape"]').select_option(p[6].lower())
        w.wait(300)
    return True


def _body_text(w: Walk, field: str, value) -> bool:
    """body_sectionsN / body_gridsN: the text boxes ``sections`` / ``grids`` of the newest body card."""
    try:
        e = w.pg.locator(f'#bodyEditor .link-card').last.locator(f'[data-body-field="{field}"]')
        if not e.count():
            return False
        e.scroll_into_view_if_needed()
        e.fill(str(value))
        e.press("Tab")
        w.wait(400)
        return True
    except Exception:  # noqa: BLE001
        return False


def _own_structure(w: Walk) -> None:
    """ASE / freeplay jobs start on the built-in plant and hide the structure source buttons: press "My structure"
    (``data-plant-kind="own"``) first when it is there and not yet pressed."""
    own = w.pg.locator('button[data-plant-kind="own"]')
    if own.count() and own.first.get_attribute("aria-pressed") == "false":
        own.first.click()
        w.wait(1200)


def _control_fields(w: Walk, spec) -> bool:
    """controlN "name, surface, hinge, eta0, eta1": "+ Control" on the Aero geometry step, then the inspector rows
    Name / On surface / Hinge line / Span from / Span to of the new control.  False when a field is missing."""
    p = [x.strip() for x in str(spec).split(",")]
    if len(p) < 5 or not w.pg.locator("#btnAddControl").count():
        return False
    try:
        w.click("#btnAddControl", 700)
        row = lambda lab: w.pg.locator(f'#props .form-row:has(label:text-is("{lab}"))').first
        for lab, v in (("Name", p[0]), ("Hinge line (x/c)", p[2]), ("Span from (\u03b7)", p[3]), ("Span to (\u03b7)", p[4])):
            ctl = row(lab).locator("input").first
            ctl.fill(v)
            ctl.press("Tab")
            w.wait(250)
        row("On surface").locator("select").first.select_option(p[1])      # after the name: the name change redraws
        w.wait(300)
        return True
    except Exception:  # noqa: BLE001
        return False


def _orient_mirror(w: Walk, axis):
    """Click the Mirror button of the orientation card (writes struct_mirror <axis>)."""
    w.open_details("Orientation in the aero frame", root="#orientSection")
    b = w.pg.locator(f'#orientCard button[title*="(struct_mirror {axis})"]').first
    if b.count() == 0:
        return False
    b.scroll_into_view_if_needed()
    b.click()
    w.wait(500)
    return True


def _deck_includes(files):
    """Files named by INCLUDE cards of the Nastran decks among ``files`` (nested includes too), that exist."""
    out, todo = [], [f for f in files if f.lower().endswith((".bdf", ".dat", ".nas"))]
    while todo:
        deck = todo.pop()
        try:
            text = open(deck, errors="replace").read()
        except OSError:
            continue
        for m in re.finditer(r"^INCLUDE\s+'([^']+)'", text, re.M | re.I):
            p = os.path.normpath(os.path.join(os.path.dirname(deck), m.group(1)))
            if os.path.isfile(p) and p not in out and p not in files:
                out.append(p)
                todo.append(p)
    return out


def _wait_build(w, timeout_s=600):
    """Until the server badge no longer says "Building the model" (a heavy deck: BWB 45 takes a minute)."""
    import time as _t
    t0 = _t.time()
    while _t.time() - t0 < timeout_s:
        try:
            if not w.pg.locator("#serverBadge.busy").count():
                break
        except Exception:                                                     # noqa: BLE001
            break
        w.pg.wait_for_timeout(1000)
    w.wait_idle()
    w.wait(1500)


def replay(browser, slug, title, cfg_path, intro="", ref="", run_name=None, timeout=900,
           views=None, base_dir=None, upload_extra=(), nviews=4, mode_sel=True, notes=None):
    """Drive Studio through the whole workflow for one shipped config. Returns (badge, errors, extras)."""
    notes = notes or {}
    vals, order = parse_cfg(cfg_path)
    base = base_dir or os.path.dirname(cfg_path)
    global _BASE
    _BASE = base
    w = Walk(browser, slug, title, intro)
    # Studio asks with window.confirm before discarding edits and before overwriting a run of the same name: say yes
    w.pg.on("dialog", lambda d: d.accept())
    model, mode = vals.get("model", ""), vals.get("mode", "")
    st = vals.get("structure", "")
    done = set(SKIP)
    extras = []
    surfaces = [vals[k] for k in order if re.match(r"^surface\d+$", k)]
    controls = [vals[k] for k in order if re.match(r"^control\d+$", k)]
    stations = [vals[k] for k in order if re.match(r"^station\d+$", k)]
    plant = st in ("section", "goland_flap")
    plate = st == "plate"
    from flaap.launcher import specs as _specs
    # file-based structures; the import formats (unv, nastran_pch, nastran_op2, abaqus, modal_txt, ...) come from specs
    FILE_ST = ("nastran", "ansys", "openradioss", "openradioss_eig", "calculix", "legacy", "stl", "geometry",
               "gmsh") + tuple(getattr(_specs, "IMPORT_STRUCTURES", ()))
    cfgtxt = (f"Config: {os.path.relpath(cfg_path, ROOT).replace(os.sep, '/')} - " +
              (f"모델 `{model}` / 모드 `{mode}`" if mode else f"모델 `{model}`"))

    w.shot("start", "Studio 시작 화면", f"FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `{os.path.basename(cfg_path)}`를 "
           f"파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. {cfgtxt}")
    w.new_case()

    # ---------------------------------------------------------------- 1 job (first so the structure step shows the right picker)
    w.tab("job")
    # task card (what is computed), then the method (how) as "model:mode" in the method dropdown
    from flaap.launcher.specs import ROUTES, task_of
    eff_mode = mode or next(iter(ROUTES[model].modes))
    task = task_of(model, eff_mode) or model
    w.pg.locator(f'button[data-task="{task}"]').click()
    w.wait(900)
    try:
        w.pg.select_option("#selMode", f"{model}:{eff_mode}")
        w.wait(600)
    except Exception:
        # the hidden picker cannot be clicked; a task card with one method already sets the mode itself
        if w.pg.evaluate("() => (document.querySelector('#selMode') || {}).value") != f"{model}:{eff_mode}":
            extras.append(f"mode {mode}")
    try:   # a method far down the list (TSD, ZONA7, ...) must be in the picture: scroll it just into view
        w.pg.evaluate("""() => { const r = document.querySelector('input[type=radio]:checked');
            const c = r && (r.closest('label') || r.parentElement); if (!c) return;
            const b = c.getBoundingClientRect(), lim = innerHeight - 90; if (b.bottom <= lim) return;
            let p = c.parentElement;
            while (p && !(p.scrollHeight > p.clientHeight + 2 && /auto|scroll/.test(getComputedStyle(p).overflowY)))
                p = p.parentElement;
            (p || document.scrollingElement).scrollBy(0, b.bottom - lim); }""")
        w.wait(300)
    except Exception:
        pass
    w.shot("job", f"1. Job: {model} / {mode}", notes.get("job", f"Job 단계에서 무엇을 계산할지(task 카드 **{task}**)를 고르고, 어떻게 계산할지(method)를 "
           f"`{model} / {eff_mode}`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 "
           "탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목은 Run 단계에서 쓴다."))

    # ---------------------------------------------------------------- 2 structure
    # jobs without a structure step (whirl: the rotor / pylon model is all Conditions keys) hide the tab
    has_struct = w.pg.locator('#mainTabs button[data-tab="structure"]').is_visible()
    if has_struct:
        w.tab("structure")
    if not has_struct:
        pass
    elif plant:
        w.structure_type(st)
        w.shot("structure", f"2. Structure: 내장 plant `{st}`", notes.get("structure", "freeplay / ASE job은 모달 모델 대신 내장 plant를 쓴다. "
               "Plant 선택기에서 고르면 공력 형상 / DLM / 보간 단계는 자동으로 건너뛴다."))
        sec_keys = [k for k in order if k.startswith("section_")]
        if sec_keys:
            w.open_details("Section parameters", root="#formStructure")
            for k in sec_keys:
                done.add(k)
                if not _try_key(w, k, vals[k]):
                    extras.append(f"{k} {vals[k]}")
            w.shot("section", "2. Structure: 단면 파라미터 입력", notes.get("section",
                   "Plant `section`은 기본값(Vasconcellos 2016 풍동 단면)으로 시작한다. 다른 모델을 풀려면 Structure 단계의 **Section parameters**에 "
                   "반코드 b, 탄성축 a, 힌지 c, 질량, 무게중심 x_alpha, 관성비, 고유진동수, 감쇠비를 직접 입력한다 (`section_*` 키)."))
    elif plate:
        _own_structure(w)
        w.source("plate")
        w.shot("plate0", "2. Structure: Draw plate 선택", "**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.")
        w.tool("drawPlate")
        rl = [float(x) for x in _nums(vals.get("plate_root_le", "0,0,0"))]
        tl = [float(x) for x in _nums(vals.get("plate_tip_le", "0,1,0"))]
        rc = float(vals.get("plate_root_chord", 0.5))
        tc = float(vals.get("plate_tip_chord", rc))
        try:
            w.fit()
            w.drag_world((rl[0], rl[1]), (tl[0] + tc, tl[1]))
        except Exception as e:                        # canvas drag is a convenience; typed values below are exact
            extras.append(f"plate drag skipped ({e})")
        w.shot("plate_draw", "2. Structure: 평판 윤곽을 캔버스에 그린다", "Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.")
        _plate_fields(w, vals)
        w.shot("plate_fields", "2. Structure: 정확한 치수 입력", f"오른쪽 Inspector에 루트 앞전 {vals.get('plate_root_le')}, 루트 코드 {vals.get('plate_root_chord')} m, "
               f"팁 앞전 {vals.get('plate_tip_le')}, 팁 코드 {vals.get('plate_tip_chord')} m를 입력한다.")
        for k in ("plate_root_le", "plate_root_chord", "plate_tip_le", "plate_tip_chord"):
            done.add(k)
        for k in ("thickness", "material", "young", "poisson", "material_density", "nmodes", "damping",
                  "plate_nchord", "plate_nspan", "clamp"):
            if k in vals:
                done.add(k)
                if not (_plate_prop(w, k, vals[k]) if k in PLATE_ROWS else _try_key(w, k, vals[k])):
                    extras.append(f"{k} {vals[k]}")
        w.shot("plate_props", "2. Structure: 두께, 재료, 모드 수", "판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.")
    elif st in FILE_ST:
        _own_structure(w)
        w.source("file")
        w.structure_type(st)
        w.shot("structure_type", f"2. Structure: Import file → `{st}`", f"**Import file** 아래에서 모델 종류 `{st}`를 고른다. 3D 영역에 파일을 놓으라는 안내가 뜬다.")
        files = []
        sf = vals.get("structure_file")
        if sf:
            p = os.path.normpath(os.path.join(base, sf))
            if st == "legacy":     # the deck = four text files of the Fortran folder; structure_file is their folder
                files = [os.path.join(p, f) for f in ("LEE_input.txt", "M_K.txt", "MODESHAPE_input.txt", "atmosphere_input.txt")
                         if os.path.isfile(os.path.join(p, f))]
            else:
                files = [p] if os.path.isfile(p) else [os.path.join(p, f) for f in sorted(os.listdir(p))
                                                        if f.lower().endswith((".dat", ".txt", ".f06", ".bdf", ".vtk"))] if os.path.isdir(p) else []
        bf = vals.get("bulk_file")
        if bf and os.path.isfile(os.path.normpath(os.path.join(base, bf))):
            files.append(os.path.normpath(os.path.join(base, bf)))
        ff = vals.get("frequency_file")
        if ff and os.path.isfile(os.path.normpath(os.path.join(base, ff))):
            files.append(os.path.normpath(os.path.join(base, ff)))
            done.add("frequency_file")
        files += [os.path.normpath(os.path.join(base, f)) for f in upload_extra]
        files += [f for f in _deck_includes(files) if f not in files]     # INCLUDE files of a Nastran deck go up with it
        if files:
            w.upload(files, wait=6000)
        if st == "legacy" and files:
            # Studio stores the dropped files in one folder; the legacy reader wants that folder as structure_file
            cur = w.pg.locator('main:visible [name="structure_file"]').first.input_value()
            w.structure_type("legacy")
            _try_key(w, "structure_file", os.path.dirname(cur.replace("\\", "/")) if cur else "")
        w.shot("structure_loaded", "2. Structure: 파일을 올린 뒤", "파일을 올리면 서버가 모델을 읽어 노드와 모드를 미리보기로 만든다. "
               "파일 경로는 서버에 올라간 사본의 `structure_file`로 기록된다.")
        if vals.get("spline_bulk") and vals.get("spline_bulk") == vals.get("bulk_file"):
            try:                                     # same deck: point spline_bulk at the uploaded copy of bulk_file
                vals["spline_bulk"] = w.pg.locator('main:visible [name="bulk_file"]').first.input_value() or vals["spline_bulk"]
            except Exception:
                pass
        ad = vals.get("aero_deck")
        for key, src in (("structure_file", sf), ("bulk_file", bf)):
            if src and ad and os.path.normpath(os.path.join(base, ad)) == os.path.normpath(os.path.join(base, src)):
                try:                                 # same deck: point aero_deck at the uploaded copy of that file
                    vals["aero_deck"] = w.pg.locator(f'main:visible [name="{key}"]').first.input_value() or vals["aero_deck"]
                    vals["structure_file_uploaded"] = vals["aero_deck"]
                except Exception:
                    pass
                break
        for k in ("units","nmodes", "damping", "length_scale", "mass_scale", "mesh_size", "thickness", "material", "fe_type", "element",
                  "young", "poisson", "material_density", "mesh_order", "mesh_save", "recombine",
                  "clamp", "clamp_group", "subcase", "rigid_modes", "rigid_body_axes", "rigid_body_ref",
                  "unsupported_cards"):    # before the aero steps: a deck with DMIG / EPOINT is built only with "ignore"
            if k in vals:
                done.add(k)
                if not _try_key(w, k, vals[k]):
                    extras.append(f"{k} {vals[k]}")
        done.update({"structure_file", "bulk_file"})
        try:                                     # the shot shows the units at the top and, below them, the rigid-body keys
            w.pg.evaluate("""(keys) => {
                const q = (k) => document.querySelector('main:not([hidden]) [name="' + k + '"], main:not([hidden]) [data-key="' + k + '"]');
                const u = q('units'); if (u) (u.closest('.form-row') || u).scrollIntoView({block: 'start'});
                for (const k of keys) { const e = q(k); if (!e) continue;
                    const r = e.getBoundingClientRect(); if (r.bottom > innerHeight - 90) e.scrollIntoView({block: 'center'}); }
            }""", [k for k in ("rigid_body_axes", "rigid_modes") if k in vals])
            w.wait(300)
        except Exception:
            pass
        w.shot("structure_keys", "2. Structure: 불러오기 설정", "모드 수, 길이/질량 단위 환산 등 불러오기 키를 입력한다.")
        if os.environ.get("FLAAP_WALK_ADVANCED"):     # tutorial decks: one more picture, the advanced structure settings
            try:                                     # (NNb_structure_advanced.png, not a numbered step)
                w.pg.evaluate("""() => { const e = document.querySelector('main:not([hidden]) [name="unsupported_cards"]');
                    if (e) e.scrollIntoView({block: 'center'}); }""")
                w.wait(900)
                w.wait_idle()
                w.pg.mouse.move(w.pg.viewport_size["width"] * 0.42, 18)
                w.wait(300)
                w.pg.screenshot(path=os.path.join(w.dir, f"{len(w.steps):02d}b_structure_advanced.png"))
            except Exception:
                pass
    elif st == "beam":
        # Beam card of the Structure step: uniform section properties typed into the beam_* fields (no model-type
        # selector is shown for it, so w.structure_type("beam") would wait on a hidden #structureType)
        w.source("beam")
        w.shot("beam0", "2. Structure: Beam 선택", "**Beam**을 누르면 균일 단면 외팔보(탄성축 기준) 입력 카드가 나타난다. 공력 평면형은 이 보의 길이와 코드를 가진 직사각형이다.")
        for k in ("beam_span", "beam_chord", "beam_ei", "beam_gj", "beam_mass", "beam_inertia", "beam_ea", "beam_cg", "beam_sweep",
                  "nmodes", "damping", "nelem"):
            if k in vals:
                done.add(k)
                if not _try_key(w, k, vals[k]):
                    extras.append(f"{k} {vals[k]}")
        w.shot("structure", "2. Structure: 보 단면 물성 입력", "스팬, 코드, 굽힘강성 EI, 비틀림강성 GJ, 단위길이당 질량과 관성, 탄성축과 무게중심 위치, 모드 수를 입력한다 (`beam_*` 키).")
    elif st:
        w.source("preset")
        w.structure_type(st)
        # a built-in example fills the conditions of its shipped config; the replay types the validation config's own
        # values, so those are cleared first (keys the validation config does not set must keep the route default)
        clr = w.pg.locator('#presetNote button')
        if clr.count() and clr.first.is_visible():
            clr.first.click()
            w.wait(500)
        for k in ("nmodes", "damping", "nelem", "experimental_frequencies", "rigid_modes"):
            if k in vals:
                done.add(k)
                if not _try_key(w, k, vals[k]):
                    extras.append(f"{k} {vals[k]}")
        w.shot("structure", f"2. Structure: 내장 구조 `{st}`", f"**Use preset**에서 `{st}`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 "
               "모드 수 `nmodes`와 감쇠만 입력한다.")
    else:
        w.shot("structure", "2. Structure: 이 해석은 구조 모델이 필요 없음", "이 job은 공력만 계산하므로 구조를 정하지 않는다 (설정 파일에도 `structure` 키가 없다).")

    if vals.get("struct_mirror") in ("x", "y", "z") and not plant:
        if _orient_mirror(w, vals["struct_mirror"]):
            done.add("struct_mirror")
            w.shot("orient_mirror", "2. Structure: 구조 방향 — 거울 복제", f"**Orientation in the aero frame** 카드의 Mirror 버튼으로 구조를 `{vals['struct_mirror']}` 면에 대해 거울 복제한다 "
                   f"(`struct_mirror {vals['struct_mirror']}`). 반쪽 모델을 쓸 때 사용한다.")
    # ---------------------------------------------------------------- 3 aero geometry
    # steps the job does not need are hidden in Studio (modal: no aero steps); the walk leaves them out too
    def shown(tab):
        return w.pg.locator(f'#mainTabs button[data-tab="{tab}"]').is_visible()

    if not plant and shown("aero"):
        w.tab("aero")
        if "symmetry" in vals:                       # before the shots: the picture shows the case's own mirror plane
            done.add("symmetry")
            if not _try_key(w, "symmetry", vals["symmetry"]):
                extras.append(f"symmetry {vals['symmetry']}")
        if surfaces:
            w.view2d()
            for i, sp in enumerate(surfaces):
                w.tool("select")
                w.click("#btnAddSurface", 900)
                w.shot(f"surface{i + 1}_added", f"3. Aero geometry: surface{i + 1} 추가", "**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.")
                _surface_fields(w, sp)
                w.shot(f"surface{i + 1}_typed", f"3. Aero geometry: surface{i + 1} 좌표와 패널 수 입력", f"루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `{sp}`.")
        elif plate:
            w.shot("plate_surface", "3. Aero geometry: 평판이 곧 공력면", "surface를 따로 쓰지 않으면 평판 평면형이 그대로 공력 패널면이 된다. 스팬/코드 패널 수는 DLM 단계의 `nchord`/`nspan`이다.")
        elif vals.get("aero_deck") and vals.get("aero_deck") == vals.get("structure_file_uploaded") \
                and w.pg.locator('button:has-text("Use the CAERO")').count():
            # "Use the CAERO panels of", or the CAERO3 / 4 / 5 cards with their aero_method (model_tab.js deckAeroCard)
            w.pg.locator('button:has-text("Use the CAERO")').first.click()
            w.wait(3000)
            _wait_build(w)
            done.add("aero_deck")
            w.shot("aero_deck", "3. Aero geometry: Nastran 덱의 CAERO 패널 사용",
                   "구조 파일(Nastran 덱)에 CAERO1 패널, SPLINE, AESURF 카드가 있으면 **Use the CAERO panels of …** 버튼으로 그 패널을 쓴다 (`aero_deck`).")
        elif vals.get("aero_deck") and vals.get("aero_deck") != vals.get("structure_file_uploaded") \
                and os.path.isfile(os.path.normpath(os.path.join(base, vals["aero_deck"]))) \
                and w.pg.locator('button:has-text("Choose the deck"), button:has-text("Use another deck")').count():
            # a separate aero deck (DC-3: structure .bdf + aero .bdf, ZAERO input): the card's file picker uploads it
            btn = w.pg.locator('button:has-text("Choose the deck"), button:has-text("Use another deck")').first
            btn.locator("xpath=..").locator('input[type="file"]').set_input_files(
                os.path.normpath(os.path.join(base, vals["aero_deck"])))
            w.wait(3000)
            _wait_build(w)
            done.add("aero_deck")
            w.shot("aero_deck", "3. Aero geometry: 별도 공력 덱의 패널 사용",
                   f"공력 패널, 조종면, 스플라인이 구조 파일과 다른 덱(`{os.path.basename(vals['aero_deck'])}`)에 있으면 "
                   "**Choose the deck…**로 그 파일을 올린다 (`aero_deck`).")
        else:
            w.shot("aero_preset", "3. Aero geometry: 내장 구조의 평면형", "내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.")
        for k in order:
            if k.startswith("station") and IDX.match(k):
                if not surfaces:
                    w.view2d()
                w.click("#btnAddStation", 700)
                _station_fields(w, vals[k])
                w.shot(f"{k}_typed", f"3. Aero geometry: {k} 모니터 스테이션", f"**+ Station**으로 하중 모니터 스테이션을 추가하고 이름, 위치, 절단면 법선을 입력한다: `{vals[k]}`.")
        if controls:
            for k in order:
                if IDX.match(k) and k.startswith("control"):
                    if surfaces and _control_fields(w, vals[k]):
                        w.shot(f"{k}_typed", f"3. Aero geometry: {k} 조종면", f"**+ Control**로 조종면을 추가하고 이름, 면, 힌지선, 스팬 범위를 입력한다: `{vals[k]}`.")
                    else:
                        extras.append(f"{k} {vals[k]}")
        for k in order:
            if IDX.match(k):
                done.add(k)

    # ---------------------------------------------------------------- 4/5/6 DLM, interpolation, conditions
    if not plant:
        for tab, label in (("dlm", "4. DLM panels"), ("spline", "5. Interpolation")):
            if not shown(tab):
                continue
            try:                                             # the step name Studio shows (VLM / TSD / DLM panels, ...)
                shown_name = " ".join(w.pg.locator(f'#mainTabs button[data-tab="{tab}"]').inner_text().split())
                m = re.match(r"^(\d+)\s*(.+)$", shown_name)
                if m:
                    label = f"{m.group(1)}. {m.group(2)}"
            except Exception:  # noqa: BLE001
                pass
            w.tab(tab)
            # two passes: a key shown only once another one of this step is set (machbox_nx after aero_method
            # machbox) is typed here too, not sent to the Config text
            for _pass in range(2):
                if _pass:                                # the form redraws once the focus has left it
                    w.pg.evaluate("() => document.activeElement && document.activeElement.blur()")
                    w.wait(2000)
                    w.wait_idle()
                keys = [k for k in order if k not in done and _container(w, k) and STEP_OF.get(_container(w, k)) == tab]
                for k in keys:
                    done.add(k)
                    if not _try_key(w, k, vals[k]):
                        extras.append(f"{k} {vals[k]}")
            if tab == "dlm":                                 # zona6 fuselage bodies: Bodies editor below the aero keys
                for k in [k for k in order if k not in done and re.match(r"^body\d+$", k)]:
                    if _body_fields(w, vals[k]):
                        done.add(k)
                        for stem, field in (("body_sections", "sections"), ("body_grids", "grids")):
                            if f"{stem}{k[4:]}" in vals and _body_text(w, field, vals[f"{stem}{k[4:]}"]):
                                done.add(f"{stem}{k[4:]}")
                        w.shot(f"{k}_typed", f"{label}: {k} 동체 (ZONA6)",
                               f"**+ Body**로 3-D 동체를 추가하고 이름, 기수 위치 (x, y, z), 길이, 최대 반경, 기수/꼬리 형상을 입력한다: `{vals[k]}`. "
                               "aero_method zona6 (또는 auto)에서만 보이는 편집기이다.")
            _clear_template(w, vals)
            w.shot(tab, f"{label}", notes.get(tab, "패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다." if tab == "dlm"
                   else "구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다."))
    w.tab("analysis")
    keys = [k for k in order if k not in done and not IDX.match(k)]
    for k in keys:
        if LOOP_KEYS.match(k):                       # sensorN / elementN / actuatorN of the Control loop page
            done.add(k)
            if not _loop_row(w, k, vals[k]):
                extras.append(f"{k} {vals[k]}")
            continue
        if ROW_KEYS.match(k):                        # wing_modeN: "+ Wing mode" and the row's fields
            done.add(k)
            if not _row_key(w, k, vals[k]):
                extras.append(f"{k} {vals[k]}")
            continue
        c = _container(w, k)
        if c in ("routeForm",) or (plant and c in ("routeForm", "formStructure")):
            done.add(k)
            if not _try_key(w, k, vals[k]):
                extras.append(f"{k} {vals[k]}")
        elif c:
            done.add(k)
            if not _try_key(w, k, vals[k]):
                extras.append(f"{k} {vals[k]}")
        else:
            extras.append(f"{k} {vals[k]}")
            done.add(k)
    _clear_template(w, vals)
    if any(re.match(r"^(load|nonlinear)\d+$", k) for k in order):   # typing a row scrolls the page: show it again
        w.pg.evaluate("() => { document.activeElement && document.activeElement.blur();"
                      " document.querySelectorAll('*').forEach(e => { if (e.scrollTop) e.scrollTop = 0; }); window.scrollTo(0, 0); }")
        w.wait(600)
    w.shot("analysis", "6. Conditions: 해석 조건과 옵션", notes.get("analysis", "고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 "
           "**Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수."))

    # ---------------------------------------------------------------- 7 run
    w.tab("run")
    if vals.get("title"):                            # Case title sits on the Run step (empty = the suggested title)
        w.pg.fill("#jobTitle", vals["title"])
        w.pg.locator("#jobTitle").dispatch_event("input")
        w.wait(300)
    if extras:
        cur = w.pg.input_value("#cfgText")
        w.set_config_text(cur.rstrip("\n") + "\n% --- keys without a form control, added in the Config text ---\n" + "\n".join(extras) + "\n")
    w.shot("config", "7. Run: 생성된 config", "GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다."
           + (f" (폼 컨트롤이 없는 키는 직접 추가: {', '.join(e.split()[0] for e in extras)})" if extras else ""))
    diag_txt = ""
    try:
        diag_txt = w.diag()
    except Exception:
        pass
    w.pg.click('#bottomSeg button[data-pane="cfg"]') if w.pg.locator('#bottomSeg button[data-pane="cfg"]').count() else None
    w.shot("diag", "7. Run: 실행 전 점검 (Validate)", "실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.\n\n```\n" + diag_txt.strip()[:600] + "\n```")
    name = run_name or re.sub(r"[^a-z0-9_]+", "_", slug.lower())
    badge = w.run(name, timeout=timeout)
    w.shot("run_done", "7. Run: 실행 결과", f"실행이 끝났다: `{badge}`. 로그는 Run log 탭에서 볼 수 있다.")

    # ---------------------------------------------------------------- 8 results
    res_text = ""
    try:
        w.results()
        vs = w.result_views()
        w.shot("results", "8. Results: 결과 첫 화면", f"결과 화면. 상단 탭에서 볼 그래프를 고른다: {', '.join(vs)}.")
        want = views or vs[1:1 + nviews]
        for v in want:
            if w.result_view(v):
                w.shot("view_" + v, f"8. Results: {v}", notes.get("view_" + v, f"`{v}` 결과 화면."))
    except Exception as e:
        extras.append(f"results step failed: {e}")
    outs = sorted(glob.glob(os.path.join(ROOT, "output", f"studio_{name}*", "results.txt")), key=os.path.getmtime)
    if outs:
        with open(outs[-1], encoding="utf-8") as f:
            res_text = "".join(f.readlines()[:40])
    summary = notes.get("summary", "")
    if ref:
        summary += ("\n\n" if summary else "") + "**기준값**: " + ref
    if res_text:
        summary += "\n\n**results.txt (앞부분)**\n```\n" + res_text.strip() + "\n```"
    errs = w.finish(summary)
    return badge, errs, extras


def _clear_template(w: Walk, vals: dict) -> None:
    """The new-case template pre-fills mach 0.3 / density 1.225 / velocities 10,150,36. A case whose shipped config does not set
    them must not keep them (they would change the result): the field is emptied so the route default applies."""
    for k, tv in (("mach", "0.3"), ("density", "1.225"), ("velocities", "10, 150, 36")):
        if k in vals:
            continue
        try:
            loc = w.pg.locator(f'main:visible [name="{k}"]').first
            if loc.count() and loc.input_value().replace(" ", "") == tv.replace(" ", ""):
                w.key(k, "")
        except Exception:
            pass


_BASE = None      # folder of the config being replayed (relative file names in it)

# indexed rows typed through the generic row editor of rows.js (a "+ <label>" button, one card per row, its fields
# addressed by data-row-field): "wing_mode1 name=q1 mass=858.39 ..." (whirl support wing_modes)
ROW_KEYS = re.compile(r"^(wing_mode)(\d+)$")


def _row_fields(v):
    """``"name=q1 mass=858.39 translation=0,0,5.1"`` -> ``[["name", "q1"], ...]``; None unless every token is
    field=value (a positional row cannot be typed field by field)."""
    toks = str(v).split()
    fields = [t.split("=", 1) for t in toks if "=" in t]
    return fields if fields and len(fields) == len(toks) else None


def _row_key(w: Walk, k: str, v) -> bool:
    """Type one ``field=value ...`` row (ROW_KEYS) into its row editor: open the group, "+ <label>", fill the new
    card's fields.  False (the key then goes to the Config text) when the editor or a field is not there."""
    m = ROW_KEYS.match(k)
    fields = _row_fields(v) if m else None
    if not fields:
        return False
    sel = f'main:visible .rows-editor[data-rows="{m.group(1)}"]'
    try:
        ed = w.pg.locator(sel)
        if not ed.count():
            return False
        ed.first.evaluate("e => { const d = e.closest('details'); if (d) d.open = true; }")
        w.wait(300)
        n0 = w.pg.locator(f"{sel} .link-tag").count()
        add = w.pg.locator(f"{sel} > .rows-head button").last          # the "+ Wing mode" button
        add.scroll_into_view_if_needed()
        add.click()
        w.wait(600)
        for f, x in fields:
            inp = w.pg.locator(f'{sel} input[data-row-field="{f}"]')     # re-read: the editor redraws after each field
            if inp.count() <= n0:
                return False
            inp.nth(n0).fill(x)
            inp.nth(n0).press("Tab")
            w.wait(250)
        return True
    except Exception:  # noqa: BLE001
        return False


# the Control loop page (ASE): one row editor per family (rows.js loopBlock); positional fields first, then field=value
LOOP_KEYS = re.compile(r"^(sensor|element|actuator|load|nonlinear)(\d+)$")   # also loadN / nonlinearN
LOOP_POS = {"sensor": ("name", "kind"), "element": ("name", "type"),
            "actuator": ("control", "order", "f_hz", "zeta", "tau"), "load": (), "nonlinear": ("type",)}


def _item_order(kind: str, card, pos: list, fields: list) -> list:
    """The order in which a loadN / nonlinearN row can be typed: the choice that decides which fields exist first."""
    items = list(zip(LOOP_POS[kind], pos)) + fields
    d = dict(items)
    if kind == "nonlinear":                                   # location, then the type (its change redraws the card)
        loc = [(n, x) for n, x in items if n in ("celas", "node", "control")]
        rest = [(n, x) for n, x in items if n not in ("celas", "node", "control", "type")]
        return loc + [("type", d.get("type", "freeplay"))] + rest
    what = "motion" if "motion" in d else "control" if "control" in d else "force"
    first = [] if what == "force" else [("what", what)]
    if what == "force" and "dof" not in d:
        first.append(("dof", ""))                             # own direction (dir / mdir)
    if "shape" not in d and not card.locator('[data-row-field="phase"]').count():
        d["shape"] = "step"                                   # a new time-history row starts as a half sine
        items.append(("shape", "step"))
    rank = ("name", "control", "motion", "dof", "dir", "mdir", "node", "at", "amp", "phase", "shape", "col", "points",
            "t0", "dur")
    return first + sorted(items, key=lambda it: rank.index(it[0]) if it[0] in rank else len(rank))


def _split_row(v):
    """rows.js splitRow: ``"q45, rot_rate, at=0,0,0 axis=0,1,0"`` -> (["q45", "rot_rate"], [("at", "0,0,0"), ...])."""
    text = re.sub(r"\s*=\s*", "=", str(v))
    pos, fields, cur = [], [], None
    for t in (t for t in re.split(r"[\s,;]+", text) if t):
        if "=" in t:
            name, x = t.split("=", 1)
            cur = [name.lower(), [x] if x else []]
            fields.append(cur)
        elif cur:
            cur[1].append(t)
        else:
            pos.append(t)
    return pos, [(n, ",".join(x)) for n, x in fields]


def _loop_set(w: Walk, card, name, value) -> bool:
    """Set one field of a row card: a select, a text / number box, or the x, y, z boxes ``<name>0..2`` of a vector."""
    if name == "points":                                            # x, f pairs: the mini table with "+ Point"
        nums = str(value).split(",")
        while card.locator('input[data-row-field^="x"]').count() < len(nums) // 2:
            card.get_by_role("button", name="+ Point").click()
            w.wait(400)
        for i, x in enumerate(nums):
            box = card.locator(f'input[data-row-field="{"fx"[i % 2 == 0]}{i // 2}"]')
            box.fill(x.strip())
            box.press("Tab")
            w.wait(100)
        return True
    ctl = card.locator(f'[data-row-field="{name}"]').first
    if not ctl.count():
        return False
    ctl.evaluate("""e => { for (let d = e.closest('details.row-more'); d; d = d.parentElement.closest('details.row-more'))
        d.open = true; }""")
    ctl.scroll_into_view_if_needed()
    tag = ctl.evaluate("e => e.tagName")
    if tag == "SELECT":
        ctl.select_option(str(value))
    elif tag == "DIV":                                              # vec: boxes data-row-field=<name>0, <name>1, ...
        for i, x in enumerate(str(value).split(",")):
            box = card.locator(f'input[data-row-field="{name}{i}"]').first
            box.fill(x.strip())
            box.press("Tab")
            w.wait(150)
    else:
        ctl.fill(str(value).replace(",", ", ") if name in ("num", "den", "in", "out") else str(value))
        ctl.press("Tab")
    w.wait(250)
    return True


def _loop_row(w: Walk, k: str, v) -> bool:
    """Type one sensorN / elementN / actuatorN into the Control loop page's row editor: "+ <label>", the positional
    fields, then the field=value fields (the editor redraws after every field).  A row that cannot be typed (a field
    or a select option is missing) is removed again and False returned, so the key goes to the Config text instead."""
    m = LOOP_KEYS.match(k)
    kind = m.group(1)
    pos, fields = _split_row(v)
    sel = f'main:visible .rows-editor[data-rows="{kind}"]'
    try:
        ed = w.pg.locator(sel)
        if not ed.count():
            return False
        ed.first.evaluate("e => { for (let d = e.closest('details'); d; d = d.parentElement && d.parentElement.closest('details')) d.open = true; }")
        w.wait(300)
        n0 = w.pg.locator(f"{sel} .row-card").count()
        add = w.pg.locator(f"{sel} > .rows-head button").last
        add.scroll_into_view_if_needed()
        add.click()
        w.wait(600)
    except Exception:  # noqa: BLE001
        return False
    key = f"{kind}{n0 + 1}"
    card = w.pg.locator(f'{sel} .row-card[data-key="{key}"]')
    ok = True
    try:
        items = list(zip(LOOP_POS[kind], pos)) + fields
        if kind in ("load", "nonlinear"):
            items = _item_order(kind, card, pos, fields)
        for name, x in items:
            if not _loop_set(w, card, name, x):
                ok, why = False, f"no field {name}"
                break
    except Exception as exc:  # noqa: BLE001
        ok, why = False, f"{name}={x}: {str(exc).splitlines()[0][:120]}"
    if not ok:
        print(f"  [walk] {k} not typed in the row editor ({why})")
    if not ok:                                                      # leave no half-typed row behind
        rm = w.pg.locator(f'{sel} button[title="remove {key}"]')
        if rm.count():
            rm.first.click()
            w.wait(400)
    return ok


def _try_key(w: Walk, k: str, v) -> bool:
    try:
        # an input file of its own (gust profile, load table, ...): uploaded through the field's Upload… button
        up = w.pg.locator(f'main:visible input[data-upload-for="{k}"]')
        p = os.path.normpath(os.path.join(_BASE, str(v))) if _BASE and isinstance(v, str) else None
        if up.count() and p and os.path.isfile(p) and "studio_runs" not in p.replace("\\", "/").split("/"):
            up.first.set_input_files(p)
            w.wait(2500)
            return True
        # ISA altitude or density: one of the two rows is shown; pick the one this key belongs to first
        if w.pg.evaluate("""(k) => { const i = document.querySelector('main:not([hidden]) .air-pair [name="' + k + '"]');
                const r = i && i.closest('.form-row'); if (!r || !r.hidden) return false;
                r.closest('.air-pair').querySelector('[data-air="' + k + '"]').click(); return true; }""", k):
            w.wait(300)
        if w.pg.locator(f'main:visible [data-key="{k}"] button[value="{v}"]').count():
            w.seg(k, str(v))
            return True
        pick = w.pg.locator(f'main:visible .multi-pick[data-key="{k}"]')
        if pick.count():                              # tick list (sensors, export formats): its text box is hidden
            want = set(s for s in re.split(r"[\s,;]+", str(v)) if s)
            boxes = pick.first.locator('input[type="checkbox"]')
            if want <= set(boxes.nth(i).get_attribute("value") for i in range(boxes.count())):
                pick.first.scroll_into_view_if_needed()
                for i in range(boxes.count()):
                    b = boxes.nth(i)
                    if b.is_checked() != (b.get_attribute("value") in want):
                        b.click()
                        w.wait(150)
                return True
        if w.pg.locator(f'[name="{k}"]').count() == 0:
            return False
        w.key(k, v)
        return True
    except Exception:
        return False

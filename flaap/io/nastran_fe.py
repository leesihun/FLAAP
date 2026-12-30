"""Finite-element model of a Nastran bulk data deck (shell wing boxes such as the uCRM-9, bars, springs, masses).

:mod:`flaap.io.nastran` reads GRIDs and SOL 103 results; this module builds the stiffness and mass matrices
of the deck itself and solves its normal modes (SOL 103) or a linear static case (SOL 101), so that a Nastran
model can be analysed without Nastran.

Every bulk card is classified (:func:`card_class`): *supported* (below), *irrelevant* for the structural
model (aero, design, dynamic-load, damping, reduction-set, plot cards ...), a *load* card that is not
supported (``PLOAD4``, ``TEMP`` ...: an error only if a static load set uses it), or *unsupported* (a card
that would change the stiffness, mass or constraints, e.g. ``CQUAD8``, ``CTRIA6``, ``DMIG``, or an unknown
name).  Unsupported cards raise :class:`UnsupportedCardsError` with the card names and counts unless
``unsupported="ignore"`` (launcher key ``unsupported_cards ignore``: a FlaapWarning).

Supported cards
---------------
=====================  ===================================================================================
GRID / GRDSET          CP, CD (output frame: SPC / MPC / scalar components in it), PS (permanent SPC);
                       GRDSET defaults for blank CP / CD / PS.  ``CORD1R/C/S``, ``CORD2R/C/S``.
CQUAD4 / CQUADR        MITC4 bending + QM6 membrane (:mod:`flaap.structures.shell`); CTRIA3 / CTRIAR:
CTRIA3 / CTRIAR        shear-flexible DKT (:func:`dst_bending`, ``tri_shear=False``: plain DKT, warning when
                       ``D / (S A) > 0.1``) + Allman membrane.  THETA / MCID (CTRIA3 material x = G1 -> G2; an
                       MCID x axis normal to the element: warning, THETA 0), ZOFFS, membrane-bending coupling
                       (PCOMP unsymmetric, MID4) on both; corner thicknesses T1-T4 (TFLAG 0 / 1), see *Corner
                       thickness*.  Drilling penalty ``1e-6 K6ROT`` (PARAM K6ROT, default 100 as MSC), see
                       *Drilling*.  A warped quad is built on its mean plane and tied to its grids by rigid links
                       (:func:`flaap.structures.shell.warp_links`), so rigid-body motion is strain-free.
PSHELL                 MAT1 / MAT2 / MAT8; ``A = T G1``, ``D = (12I/T^3) T^3/12 G2``, ``S = (TS/T) T G3``,
                       coupling ``B = -T^2 G4`` (MID4, quads; see below), mass ``rho T + NSM``.
PCOMP / PCOMPG         MAT8 / MAT1 / MAT2 plies -> A, B, D (classical lamination theory), Z0 (default -T/2),
                       ply angles from the element material axis, LAM blank / SYM, mass sum(rho t) + NSM,
                       transverse shear ``5/6 sum(Gs t)`` (FLAAP choice, not Nastran's own shear model).
CBAR / BAROR / PBAR    Timoshenko 12-DOF beam (K1/K2 shear factors, blank = rigid in shear), orientation
CBEAM / PBEAM          X or G0, OFFT (B/G/O; an integer in CBAR / BAROR field 9 is the old flag F, 1 vector,
                       2 G0: :func:`_bar_flag`), offsets WA/WB (rigid links), pin flags PA / PB (released DOFs
                       statically condensed), I12 (principal axes), distributed NSM.  PBEAM / PBEAML taper:
                       8 constant-section pieces, PBEAM A, I1, I2, I12, J, NSM (PBEAML dimensions) linear
                       between the stations, inner nodes condensed (FLAAP choice, see :func:`bar_element`).
PBARL / PBEAML         ROD, TUBE, TUBE2, BAR, BOX, BOX1, I, I1, CHAN, CHAN1, CHAN2, T, T1, T2, L, HAT, HAT1,
                       CROSS, H, Z sections (GROUP MSCBML0); section axes as the NX / Altair
                       PBARL figures, BAR section within 0.8 % of ccx B32R; J of the open / multi-part sections
                       as pyNastran's NX-calibrated formulas (:func:`_section_rects`).  Section on the centroid
                       (a PBEAML whose shear centre is off the centroid: warning, offset not modelled).
                       Transverse shear: Nastran turns a PBARL / PBEAML into a PBAR / PBEAM with K1 / K2 (f06
                       UIM 4379) and so does FLAAP (:func:`_section_shear`): ROD 0.9, TUBE 0.5 (thin walls),
                       BOX web-area factors, as printed in Nastran f06 files of the repository.  Every other
                       type has no known K: rigid in shear (Euler-Bernoulli) with a notice, a deep short beam
                       comes out too stiff; give such a section as PBAR / PBEAM with K1 / K2 to include shear.
CROD / PROD / CONROD   axial + torsion.
CSHEAR / PSHEAR        shear panel: energy ``G t A gamma0^2`` of the centre shear strain (constant shear
                       flow), mass (rho t + NSM) A lumped at the corners; F1 / F2 blank or 0 only.  FLAAP
                       formulation: no in-plane normal stiffness (a box of CSHEAR webs needs posts / rods).
CHEXA, CPENTA, CTETRA  8/20, 6/15, 4/10 nodes, PSOLID with MAT1 (not MAT9), full Gauss integration
PSOLID                 (hex8 with incompatible modes, as ccx C3D8I).  Translations only: the rotations of
                       grids that only solids use are removed and returned from the translations
                       (:meth:`NastranFE._solid_rotations`).  Linear tet4 / penta6 lock in bending (-65 %).
CELAS1/2, PELAS        scalar springs (grounded if the 2nd grid is blank), in the grids' CD frames.
CBUSH / PBUSH          K1..K6 in the element frame (CID or GA->GB + X/G0), location S (OCID -1).
CONM1, CONM2, CMASS1/2 lumped masses (CONM2 offset and inertia; ``PMASS``).
GENEL                  general element: K or Z (inverted) on the UI components, UD + S optional; stiffness
                       ``[[K, -K S], [-S^T K, S^T K S]]`` in the grids' CD frames (no damping / mass terms).
RBE1, RBE2, RBE3, RBAR, MPC  eliminated by a transformation ``u = T u_ind`` (chains resolved); MPCADD, SPCADD.
SPC / SPC1             SPC set from the case control ``SPC = n``; ``SPC1 ... G1 THRU G2``.
FORCE MOMENT GRAV LOAD static loads; EIGRL / EIGR (ND), PARAM WTMASS / COUPMASS.
=====================  ===================================================================================

Errors by design (instead of a silent approximation): unsupported cards (default), PBEAM warping / varying
offsets of the neutral or mass axis, PBARL / PBEAML types other than the ones above, PCOMP LAM other than
blank / SYM, PCOMP with corner thicknesses, ZOFFS with corner thicknesses, PSHEAR F1 / F2, PBUSH mass,
CBUSH OCID >= 0, RBE3 UM, SPC on a dependent DOF, two constraints on one dependent DOF, a deck that
defines SPC sets but whose case control selects none (it would run free-free), several SPC sets in a bare
bulk file, enforced SPC displacements in a static solution, load sets with unsupported load cards.

Conventions: FLAAP's fibre strain is ``eps(z) = eps0 + z kappa`` with ``z`` along the element normal; Nastran's
curvature has the opposite sign, so MID4 enters as ``B = -T^2 G4`` (reproduces Nastran SOL 103 / 101 of the
uCRM-9 wing box; the opposite sign gives +6 % frequencies) and a PCOMP enters with the classical
``B = 1/2 sum Qbar (z_k+1^2 - z_k^2)``.  ``ZOFFS`` moves the reference plane: ``B' = B + z0 A``,
``D' = D + 2 z0 B + z0^2 A``.  The coupling of quads is condensed together with the QM6 incompatible membrane
modes (:func:`coupling_quad_qm6`), so that a positive section ``[[A, B], [B, D]]`` gives a positive element
(bilinear strains alone against the softer QM6 membrane made strongly coupled sections indefinite).
Mass is lumped (``COUPMASS -1``, the Nastran default) unless ``COUPMASS > 0`` or ``lumped=False`` (consistent
shell mass, consistent bar mass with axial and transverse terms for a CBAR, plus the torsional ``rho (I1 + I2)``
term for a CBEAM).  Lumped: shells
and CBAR translations only; CBEAM translations plus the torsional inertia ``rho (I1 + I2) L / 2`` about the
axis at each end.  Checked against Nastran's grid point weight tables: the MSC fmondsp glider (CBEAM / PBEAML)
needs the CBEAM term (pitch inertia 532.03 vs f06 532.02; without it 523.40), and the Freedom4 freedlm model
(537 CBAR, COUPMASS 0) matches NX and MSC to all 7 printed digits only without a CBAR term.  The same rule
holds in MSC Nastran 2019.0 and Simcenter Nastran 2019.2 outputs of a cantilever with CBAR and with CBEAM
elements (GPWG Ixx 0 for CBAR; CBEAM torsion mode 1507.328 Hz, Ixx = rho (I1 + I2) L), and MSC's Dynamic
Analysis User's Guide (2022.2, p. 26) states it: a CBAR's lumped mass has no torsional inertia unless
BARMASS (398) = 1, a CBEAM's has it.  K and M are
assembled in the basic frame; SPC / MPC / scalar-element components refer to the grids' CD frames; mode shapes
are returned in basic.

*Drilling.*  The shells' normal rotation has a penalty ``drill G t A (theta_z - omega_z)^2`` with
``drill = 1e-6 K6ROT`` (PARAM K6ROT, default 100; MSC Nastran QRG 2022.1 PARAM K6ROT, which gives the same
``1e-6 K6ROT`` factor and default; NX documents 1e4 for modal solutions, not used here).  Concentrated
inertia about that normal (a CONM / CMASS with inertia or offset on one shell grid, or a mass hung off one
shell grid by an RBE2 / RBAR / MPC arm) is then held only by this fictitious stiffness and gives a spurious
low mode, which aeroelastic routes turn into spurious flutter.  :func:`build_nastran_fe` lists such grids
(``info["drill_mass"]``: grid, inertia, Rayleigh bound of the mode) and :meth:`NastranFE.modes` flags modes
whose kinetic energy is mostly that inertia (``info["drill_modes"]``), both as FlaapWarnings naming the
remedy (an RBE2 / RBE3 patch over several grids, a beam / CBUSH with rotational stiffness, or a larger
K6ROT).  Grids with a CTRIA3 are not checked (the Allman vertex rotation has real in-plane stiffness).

*Corner thickness.*  The MSC QRG (CQUAD4 / CTRIA3 T1-T4 and remark 4, PSHELL T, 12I/T^3, TS/T and remarks
2 and 11) defines Ti as membrane thicknesses at the grids and says that bending, transverse shear and mass
follow from the local thickness, but not how the local thickness is interpolated inside the element (the
public QRG text was re-read for this; Altair OptiStruct documents ``PARAM,SHELLTI,NO`` as switching to the
average of T1-T4).  Default (``corner_thickness="mean"``, launcher key ``nastran_corner_thickness``): an element
with T1-Tn is a constant-thickness element of the mean Ti for the stiffness (A, S with t, D with t^3, MID4
coupling with t^2); the mass of a CQUAD4 follows the corner thicknesses in both options (interpolated to the
integration points, then lumped), because the mass distribution is physical and does not depend on the stiffness
approximation (MSC HA144C SUBCASE 2: 1/3 of a bevelled element's mass at its thin side, 2/3 at the thick side).
This is an empirical choice: on the MSC HA145E / HA145G plate (4 x 7 CQUAD4, LE / TE rows bevelled 0 -> T) it gives
+0.1 / +1.1 / +0.4 / +3.6 % (Al) and +0.3 / +1.4 / +0.5 / +4.1 % (Mg) on f1-f4 against MSC's printed frequencies
(2026-12-23, with the mass following the corner thicknesses).  ``"interp"`` interpolates Ti to the quad's integration points (A, S, mass with t, D with
t^3; as COSMIC NASTRAN-95's ``quad4d.f``), which gives +3.0 / +3.8 / +2.8 / +6.4 % (Al) and +3.1 / +4.1 /
+2.8 / +6.9 % (Mg).  Triangles always use the element mean.  ``tests/test_nastran_fe_cards.py`` pins both.
"""
from __future__ import annotations

import os
import re
from collections import Counter
from dataclasses import dataclass, field

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from ..errors import InputError, id_phrase as _id_phrase, number_list as _number_list
from ..notices import warn as _fwarn
from ..structures.modal import FEModel, ModalModel, canonical_mode_signs, eigsh_det, note_mode_count
from ..structures.plate import _gauss, _jac, _shape
from ..structures.shell import (_inv2, _quad_mass, _rotate, _tri_mass, allman_membrane, apply_warp_links,
                                dkt_bending, local_frames, mitc4_bending, qm6_membrane)
from .nastran import _NAME, _bulk_lines, _f, _int0, read_bulk, repeated_card

__all__ = ["NastranDeck", "read_fe_deck", "NastranFE", "build_nastran_fe", "nastran_fe_modal", "fe_modal_model",
           "write_force_cards", "scan_card_names", "card_class", "classify_cards", "unsupported_message",
           "NastranCardError", "UnsupportedCardsError", "laminate_abd", "SUPPORTED_CARDS"]

_QUADS = ("CQUAD4", "CQUADR")
_TRIS = ("CTRIA3", "CTRIAR")
_DENSE_MAX = 1500                 # reduced models up to this size are solved densely (all finite modes)


class NastranCardError(ValueError):
    """A card, field or card combination that the FE model does not support (raised instead of a silent
    approximation).  ``advice`` (what to change, one sentence) and ``hint`` (config / deck syntax) are optional:
    the launcher's reader error (``structure_probe.read_error``) then shows them instead of the generic
    "the reader needs a deck with GRID cards" sentence."""

    def __init__(self, message, *, advice=None, hint=None):
        super().__init__(message)
        self.advice, self.hint = advice, hint


class UnsupportedCardsError(NastranCardError):
    """The deck holds cards that change stiffness, mass or constraints but are not modelled."""

    def __init__(self, msg, cards):
        super().__init__(msg)
        self.cards = dict(cards)


def _label(key: str) -> str:
    """The words of the config form for ``key`` (the launcher is imported on demand: the solver does not need it)."""
    try:
        from ..launcher import words_spec
        return words_spec.label(key)
    except Exception:                                    # noqa: BLE001 - wording only
        return key


def _grid_users(deck, grids) -> str:
    """The first element card that names one of ``grids`` (``CQUAD4 12``), or ``""`` when none is found."""
    want = {int(g) for g in grids}
    for kind, card in (("quad", "CQUAD4"), ("tri", "CTRIA3")):
        for e in deck.shells[kind]:
            if want & set(int(g) for g in e[2]):
                return f"{card} {int(e[0])}"
    for e in deck.solids:
        if want & set(int(g) for g in e[3] if g):
            return f"{e[0]} {int(e[1])}"
    for e in deck.shear:
        if want & set(int(g) for g in e[2]):
            return f"CSHEAR {int(e[0])}"
    for c in deck.conm2 + deck.conm1:
        if int(c["g"]) in want:
            return f"CONM {int(c['eid'])}"
    for eid, gn, _, gms in deck.rbe2:
        if want & ({int(gn)} | {int(g) for g in gms}):
            return f"RBE2 {int(eid)}"
    for eid, ref, _, groups in deck.rbe3:
        if want & ({int(ref)} | {int(g) for _, _, gs in groups for g in gs}):
            return f"RBE3 {int(eid)}"
    for r in deck.rbar:
        if want & {int(r[1]), int(r[2])}:
            return f"RBAR {int(r[0])}"
    for eid, indp, depp in deck.rbe1:
        if want & ({int(g) for g, _ in indp} | {int(g) for g, _ in depp}):
            return f"RBE1 {int(eid)}"
    for b in deck.bars + deck.rods:
        if want & {int(b["ga"]), int(b["gb"])}:
            return f"{b.get('card', 'CROD')} {int(b['eid'])}"
    for b in deck.bush:
        if want & {int(g) for g in (b["ga"], b["gb"]) if g}:
            return f"CBUSH {int(b['eid'])}"
    for ge in deck.genel:
        if want & {int(g) for g, _ in ge["ui"] + ge["ud"]}:
            return f"GENEL {int(ge['eid'])}"
    return ""


# ------------------------------------------------------------------ card classes
SUPPORTED_CARDS = frozenset("""
GRID GRDSET CORD1R CORD1C CORD1S CORD2R CORD2C CORD2S CQUAD4 CQUADR CTRIA3 CTRIAR PSHELL PCOMP PCOMPG
MAT1 MAT2 MAT8 CBAR BAROR PBAR PBARL CBEAM PBEAM PBEAML CROD PROD CONROD CELAS1 CELAS2 PELAS CBUSH PBUSH
CONM1 CONM2 CMASS1 CMASS2 PMASS GENEL RBE1 RBE2 RBE3 RBAR MPC MPCADD SPC SPC1 SPCADD FORCE MOMENT GRAV LOAD EIGRL EIGR
PARAM ENDDATA INCLUDE CHEXA CPENTA CTETRA PSOLID CSHEAR PSHEAR CDAMP1 CDAMP2 PDAMP CVISC PVISC""".split())
_SOLIDS = ("CHEXA", "CPENTA", "CTETRA")
LOAD_CARDS = frozenset("""
PLOAD PLOAD1 PLOAD2 PLOAD4 PLOADX1 FORCE1 FORCE2 MOMENT1 MOMENT2 RFORCE RFORCE1 ACCEL ACCEL1 TEMP TEMPD
TEMPP1 TEMPRB SPCD DEFORM SLOAD LSEQ""".split())
_IRRELEVANT = frozenset("""
FLUTTER FLFACT TRIM GUST EIGC EIGB DLOAD DAREA DELAY DPHASE RANDPS DESVAR DOPTPRM DEQATN DTABLE DLINK
PLOTEL PLOTEL3 PLOTEL4 PLOTEL6 PLOTEL8 MDLPRM DTI NLPARM NLPCI DIVERG CSSCHD UXVEC DMI CDAMP3 CDAMP4 CDAMP5 PDAMP5
ASET ASET1 OMIT OMIT1 QSET QSET1 BSET BSET1 CSET CSET1 SUPORT SUPORT1 SESET USET USET1 PBUSHT""".split())
_IRRELEVANT_PREFIX = ("AE", "CAERO", "PAERO", "SPLINE", "MKAERO", "SET", "TABLE", "TABD", "TABRND", "DRESP",
                      "DCON", "DVPREL", "DVCREL", "DVMREL", "DVGRID", "DSCREEN", "MAT", "FREQ", "TSTEP", "RLOAD",
                      "TLOAD", "MONPNT", "MONDSP", "MONSUM", "MONCNCM")
_REDUCTION = ("ASET", "ASET1", "OMIT", "OMIT1", "QSET", "QSET1", "BSET", "BSET1", "CSET", "CSET1", "SUPORT",
              "SUPORT1")
# viscous dampers built into NastranFE.B: CDAMP1 / CDAMP2 (+ PDAMP), CVISC (+ PVISC), PBUSH B on a CBUSH.  CDAMP3 /
# CDAMP4 connect scalar points only (not modelled: no scalar point carries stiffness or mass here) and CDAMP5 /
# PDAMP5 are heat capacities: skipped with a notice (_SCALAR_DAMPERS)
_DAMPING = ("CDAMP1", "CDAMP2", "PDAMP", "CVISC", "PVISC")
_SCALAR_DAMPERS = ("CDAMP3", "CDAMP4")


def full_mode_key(table, label):
    """Key of ``table`` (``fe.info["modes_full"]`` / ``omega_full``) for a mode label, ignoring blanks and case
    ("mode7" = "mode 7" = "Mode 7"); None when the label is not an FE mode of the deck."""
    if label in table:
        return label
    want = "".join(str(label).split()).lower()
    for k in table:
        if "".join(str(k).split()).lower() == want:
            return k
    return None


def card_class(name: str) -> str:
    """``supported`` | ``irrelevant`` (not part of the structural model: aero, design, dynamic loads, damping,
    reduction sets, unused material types ...) | ``load`` (a static load card that is not supported) |
    ``unsupported`` (changes stiffness / mass / constraints, or unknown)."""
    n = name.upper()
    if n in SUPPORTED_CARDS:
        return "supported"
    if n in LOAD_CARDS:
        return "load"
    if n in _REMEDY:                       # known to change the model but not modelled (before the MAT* prefix)
        return "unsupported"
    if n in _IRRELEVANT or n.startswith(_IRRELEVANT_PREFIX):
        return "irrelevant"
    return "unsupported"


def classify_cards(counts) -> dict:
    out = {"supported": {}, "irrelevant": {}, "load": {}, "unsupported": {}}
    for n, c in sorted(dict(counts).items()):
        out[card_class(n)][n] = c
    return out


_REMEDY = {
    "CQUAD8": "split each into CQUAD4 elements on the corner grids (the mid-edge nodes carry curvature that a "
              "CQUAD4 cannot), or run the deck in Nastran and import the modes",
    "CTRIA6": "replace by CTRIA3 / CQUAD4 on the corner grids (mid-edge nodes dropped), or import the modes",
    "CQUAD": "the 9-node CQUAD has no equivalent here: remesh with CQUAD4, or import the modes",
    "CELAS3": "scalar-point springs need SPOINTs, which are not modelled: use CELAS1 / CELAS2 between grid "
              "components (or a CBUSH)",
    "CELAS4": "scalar-point springs need SPOINTs, which are not modelled: use CELAS2 between grid components",
    "CMASS3": "scalar-point masses need SPOINTs, which are not modelled: use CMASS1 / CMASS2 or CONM2 on a grid",
    "CMASS4": "scalar-point masses need SPOINTs, which are not modelled: use CMASS2 or CONM2 on a grid",
    "SPOINT": "scalar points are not modelled: use grid components (CELAS1 / CELAS2 / CMASS2 between grids)",
    "DMIG": "direct matrix input (stiffness / mass / damping matrices) is not modelled: write the terms as "
            "CELAS2 / CMASS2 / CBUSH cards between grid components, or import Nastran modes of the deck",
    "MAT9": "anisotropic solid material: not modelled; use MAT1 solids (CHEXA / CPENTA / CTETRA with PSOLID), or "
            "import the modes",
    "RJOINT": "no equivalent: RBAR with the released components in CMA / CMB, or an RBE2 / MPC",
    "RROD": "no equivalent: use an RBAR with the rod's axial component dependent, or an MPC",
    "RTRPLT": "no equivalent: use RBE2 on the three grids",
    "RSPLINE": "no equivalent: use RBE3 / RBE2 or beam elements",
    "CWELD": "no equivalent: replace by RBE2 / CBAR / CBUSH between the connected grids",
    "CGAP": "nonlinear contact is not modelled: replace by a CBUSH / CELAS if the gap is closed, else remove",
}


def unsupported_message(path, cards: dict, ignored: bool = False) -> str:
    lst = ", ".join(f"{n} x{c}" for n, c in sorted(cards.items()))
    hints = "; ".join(f"{n}: {_REMEDY[n]}" for n in sorted(cards) if n in _REMEDY)
    if ignored:
        return (f"{os.path.basename(str(path))}: unsupported_cards ignore - these cards are NOT modelled: {lst}; "
                "the stiffness / mass / constraints differ from the deck's (frequencies and mode shapes are not "
                "those of the Nastran model)")
    return (f"{os.path.basename(str(path))}: cards that change stiffness, mass or constraints but are not modelled "
            f"by FLAAP's Nastran FE: {lst}.  " + (f"What to do instead - {hints}.  " if hints else "")
            + "Remedies: run the deck in Nastran (SOL 103) and import the modes "
            "('structure nastran' with the .f06, or 'structure nastran_op2' / 'nastran_pch'), or set "
            "'unsupported_cards ignore' to solve without these cards (WARNING: not the deck's model)")


# ------------------------------------------------------------------ deck text
_BEGIN = re.compile(r"^\s*BEGIN\s*BULK", re.I)
_CASE = re.compile(r"^\s*(SPC|MPC|LOAD|METHOD)\s*=\s*(\d+)", re.I)
_SINGULAR = "the stiffness matrix of the FE model is singular"
_SINGULAR_ADVICE = ("Some part has no stiffness or can move freely: check for blank or zero material and thickness fields, "
                    "unconnected grids and missing SPC cards.")
_CASE_BAD = re.compile(r"^\s*(SPC|MPC|LOAD|METHOD)\s*=\s*([^\s\d]\S*)", re.I)
_SUBCASE = re.compile(r"^\s*SUBCASE\b", re.I)


def _deck_lines(path: str, missing: list):
    """``(case_lines, bulk_lines, has_begin)``: lines before / after ``BEGIN BULK`` (INCLUDEs followed, comments
    dropped).  A file without BEGIN BULK is all bulk data."""
    pre, bulk, begun = [], [], False
    for ln in _bulk_lines(path, _missing=missing):
        if not begun and _BEGIN.match(ln):
            begun = True
            continue
        (bulk if begun else pre).append(ln)
    if not begun:
        return [], pre, False
    return pre, bulk, True


def _tokenize(lines) -> list:
    """``[(NAME, data, head)]``.  ``data[k]`` is field ``k + 2`` of the card: every small-field or free-field
    line contributes 8 fields (free-field lines are padded), every large-field line 4."""
    cards: list = []
    for ln in lines:
        if not ln.strip():
            continue
        if "\t" in ln and "," not in ln:                           # tab stops of the 8-column fields
            ln = ln.expandtabs(8)
        if "," in ln:
            tok = [t.strip() for t in ln.split(",")]
            head = tok[0].replace(" ", "")
            n = 4 if head.endswith("*") else 8
            data = tok[1:1 + n]
            data += [""] * (n - len(data))
            if len(tok) > n + 2:                                   # free field beyond field 10
                data += tok[n + 2:]
        else:
            head = ln[:8].replace(" ", "")
            if head.startswith("*") or head.endswith("*"):
                data = [ln[8 + 16 * k:24 + 16 * k].strip() for k in range(4)]
            else:
                data = [ln[8 + 8 * k:16 + 8 * k].strip() for k in range(8)]
        if head == "" or head[0] in "+*":
            if cards:
                cards[-1][1].extend(data)
            continue
        name = head.upper().rstrip("*")
        cards.append((name if _NAME.match(head) else "?", data, head))
    return cards


def scan_card_names(path: str):
    """Cheap pass for the config check: ``(Counter of bulk card names, has_case_control, missing_includes)``."""
    missing: list = []
    _, lines, begun = _deck_lines(path, missing)
    c: Counter = Counter()
    for ln in lines:
        if not ln.strip():
            continue
        head = (ln.split(",")[0] if "," in ln else ln[:8]).replace(" ", "")
        if not head or head[0] in "+*":
            continue
        c[head.upper().rstrip("*") if _NAME.match(head) else head] += 1
    return c, begun, missing


_MAT_FIELDS = {"MAT1": (1, 4), "MAT2": (1, 7), "MAT8": (1, 7)}   # data index of (E or G11 / E1, RHO)


def scan_materials(path: str) -> dict:
    """Cheap pass over the MAT1 / MAT2 / MAT8 and PARAM WTMASS cards (INCLUDEs followed): ``{"materials":
    [{"card", "mid", "E", "rho"}], "wtmass": float}`` in the deck's own units (``E`` is G11 for MAT2; RHO is
    not yet multiplied by WTMASS).  Studio's Units card and the units check use the densest material to tell
    mm-tonne-s (steel RHO 7.85e-9) from mm-kg-s (7.85e-6); a deck that cannot be read gives no materials."""
    out: dict = {"materials": [], "wtmass": 1.0}
    try:
        _, lines, _ = _deck_lines(path, [])
    except OSError:
        return out
    groups: list = []
    for ln in lines:
        head = (ln.split(",")[0] if "," in ln else ln[:8]).replace(" ", "")
        if head and head[0] not in "+*":
            name = head.upper().rstrip("*")
            groups.append([ln] if name in _MAT_FIELDS or name == "PARAM" else None)
        elif groups and groups[-1] is not None:
            groups[-1].append(ln)
    for g in groups:
        if not g:
            continue
        try:
            name, d, _ = _tokenize(g)[0]
            if name == "PARAM":
                if d and d[0].strip().upper() == "WTMASS" and len(d) > 1 and d[1].strip():
                    out["wtmass"] = _f(d[1])
                continue
            ie, ir = _MAT_FIELDS[name]
            d = _pad(d, ir + 1)
            out["materials"].append({"card": name, "mid": int(_f(d[0])), "E": _f(d[ie]), "rho": _f(d[ir])})
        except (ValueError, KeyError, IndexError):
            continue
    return out


# ------------------------------------------------------------------ deck
@dataclass
class NastranDeck:
    path: str
    grids: dict                                   # id -> (3,) basic
    frames: dict                                  # CID -> Frame
    shells: dict                                  # "quad"/"tri" -> (eid, pid, conn, theta, mcid, zoffs, tflag, tc)
    pshell: dict = field(default_factory=dict)    # pid -> dict
    pcomp: dict = field(default_factory=dict)     # pid -> dict(z0, nsm, lam, plies [(mid, t, theta)])
    mats: dict = field(default_factory=dict)      # mid -> dict(kind, G (3,3), Gs (2,2), rho[, E, Gm, nu])
    mat_card: dict = field(default_factory=dict)  # mid -> card name (also of unsupported material types)
    conm2: list = field(default_factory=list)
    conm1: list = field(default_factory=list)
    rbe2: list = field(default_factory=list)      # (eid, gn, comps, [gm...])
    rbe3: list = field(default_factory=list)      # (eid, refgrid, refc, [(wt, comps, [g...])...])
    rbar: list = field(default_factory=list)      # (eid, ga, gb, cna, cnb, cma, cmb)
    rbe1: list = field(default_factory=list)      # (eid, [(grid, comps)] independent, [(grid, comps)] dependent)
    bars: list = field(default_factory=list)      # dict(card, eid, pid, ga, gb, orient, offt, pa, pb, wa, wb ...)
    baror: dict = field(default_factory=dict)
    pbar: dict = field(default_factory=dict)      # pid -> dict(card, mid, A, I1, I2, J, nsm, K1, K2, I12 ...)
    rods: list = field(default_factory=list)      # dict(eid, ga, gb, pid | mid A J nsm)
    prod: dict = field(default_factory=dict)
    springs: list = field(default_factory=list)   # dict(eid, pid | k, g1, c1, g2, c2)
    pelas: dict = field(default_factory=dict)
    cmass: list = field(default_factory=list)
    pmass: dict = field(default_factory=dict)
    bush: list = field(default_factory=list)
    genel: list = field(default_factory=list)     # dict(eid, ui, ud, K (m, m), S (m, n)) - see _genel
    pbush: dict = field(default_factory=dict)
    pbush_b: dict = field(default_factory=dict)   # pid -> B1..B6 (viscous) of a PBUSH with a B line
    dampers: list = field(default_factory=list)   # CDAMP1 / CDAMP2: dict(card, eid, pid | value, g1, c1, g2, c2)
    pdamp: dict = field(default_factory=dict)     # pid -> B
    visc: list = field(default_factory=list)      # CVISC: dict(eid, pid, ga, gb)
    pvisc: dict = field(default_factory=dict)     # pid -> (CE, CR)
    solids: list = field(default_factory=list)    # (card, eid, pid, (grids, blank midside = 0))
    psolid: dict = field(default_factory=dict)    # pid -> dict(mid, cordm, fctn)
    shear: list = field(default_factory=list)     # (eid, pid, (g1..g4))
    pshear: dict = field(default_factory=dict)    # pid -> dict(mid, t, nsm)
    spc: dict = field(default_factory=dict)       # sid -> [(gid, comps)]
    spc_val: dict = field(default_factory=dict)   # sid -> True if an enforced (non-zero) value is given
    spcadd: dict = field(default_factory=dict)
    mpc: dict = field(default_factory=dict)       # sid -> [[(g, comp, a), ...] per equation]
    mpcadd: dict = field(default_factory=dict)
    ps: dict = field(default_factory=dict)        # gid -> comps (GRID / GRDSET PS)
    cd: dict = field(default_factory=dict)        # gid -> CD (non-zero only)
    force: dict = field(default_factory=dict)     # sid -> [(gid, cid, (3,))]
    moment: dict = field(default_factory=dict)
    grav: dict = field(default_factory=dict)      # sid -> (cid, (3,))
    load: dict = field(default_factory=dict)      # sid -> (S, [(Si, Li)])
    load_other: dict = field(default_factory=dict)  # sid -> {card: count} of unsupported load cards
    params: dict = field(default_factory=dict)
    case: dict = field(default_factory=dict)      # case control: spc, mpc, load, method
    has_case: bool = False                        # a run deck (executive / case control before BEGIN BULK)
    n_subcases: int = 0
    subcases: list = field(default_factory=list)  # [{"id", "spc", "load", ...}] per SUBCASE, globals inherited
    eigrl: dict = field(default_factory=dict)     # sid -> nd
    skipped: dict = field(default_factory=dict)   # card name -> count (not used by the FE model)
    reduction: list = field(default_factory=list)  # (card name, fields) of ASET / OMIT / SUPORT ... (_REDUCTION)
    unsupported: dict = field(default_factory=dict)  # card name -> count (stiffness / mass / constraint cards)
    unresolved: dict = field(default_factory=dict)
    missing_includes: list = field(default_factory=list)


def _comps(s: str) -> list[int]:
    if str(s).strip().strip("0123456"):
        raise NastranCardError(f"'{str(s).strip()}' is not a list of components (digits 1 to 6)")
    return sorted({int(c) - 1 for c in str(s).strip() if c in "123456"})


def _pad(d, n):
    return d + [""] * (n - len(d)) if len(d) < n else d


def _is_int(s: str) -> bool:
    return bool(re.fullmatch(r"[+-]?\d+", s.strip()))


def _mat2_G(d):
    g11, g12, g13, g22, g23, g33 = (_f(x) for x in d[1:7])
    return np.array([[g11, g12, g13], [g12, g22, g23], [g13, g23, g33]])


def _mat1(d, path):
    d = _pad(d, 5)
    mid = int(d[0])
    eb, gb, nb = (not d[1]), (not d[2]), (not d[3])
    E, G, nu, rho = _f(d[1]), _f(d[2]), _f(d[3]), _f(d[4])
    if nb and (eb or gb):                                         # Nastran: both blank -> both 0.0
        _fwarn(f"{os.path.basename(path)}: MAT1 {mid}: NU and {'E' if eb else 'G'} blank -> both 0.0 (Nastran rule)"
               f"{': no shear stiffness' if gb else ''}", stacklevel=4)
    elif eb:
        E = 2 * (1 + nu) * G
    elif gb:
        G = E / (2 * (1 + nu))
    elif nb:
        if E == 0 or G == 0:
            raise NastranCardError(f"MAT1 {mid}: {'E' if E == 0 else 'G'} is 0 and NU is blank, "
                                   "so NU = E/(2G) - 1 cannot be computed",
                                   advice="Correct the value, or give NU and leave E or G blank.")
        nu = E / (2 * G) - 1
    if abs(nu) == 1:
        raise NastranCardError(f"MAT1 {mid}: NU is {nu:g}; it must lie between -1 and 0.5")
    bad = []         # Nastran's "unreasonable ... E, G or NU" (NX USER WARNING 2251, MSC 9994: freedlm NU 16.76)
    if not -1.0 < nu <= 0.5:
        bad.append(f"NU {nu:.6g} outside (-1, 0.5]" + (" (from E and G)" if nb and not (eb or gb) else ""))
    if E < 0 or G < 0:
        bad.append(f"negative {'E' if E < 0 else 'G'}")
    odd = None       # E, G, NU all given and E != 2 (1 + NU) G: NX 2306 does not warn (N2A BWB MAT1 2 E 325, G 125000)
    if not (eb or gb or nb) and G > 0 and not bad and abs(E / (2 * (1 + nu) * G) - 1) > 0.01:
        odd = f"E / (2 (1 + NU) G) = {E / (2 * (1 + nu) * G):.4g}"
    c = E / (1 - nu * nu)
    return mid, dict(kind="MAT1", G=np.array([[c, nu * c, 0], [nu * c, c, 0], [0, 0, G]]), Gs=G * np.eye(2),
                     rho=rho, E=E, Gm=G, nu=nu, suspect=bad, independent_g=odd)


def _mat8(d):
    d = _pad(d, 8)
    mid = int(d[0])
    E1, E2, nu12, G12, G1z, G2z, rho = (_f(x) for x in d[1:8])
    if E1 <= 0 or E2 <= 0:
        raise ValueError("E1 and E2 must be > 0")
    nu21 = nu12 * E2 / E1
    den = 1.0 - nu12 * nu21
    Q = np.array([[E1 / den, nu12 * E2 / den, 0.0], [nu12 * E2 / den, E2 / den, 0.0], [0.0, 0.0, G12]])
    stiff = 1e3 * max(G12, 1e-30)                                # blank G1Z / G2Z: rigid in transverse shear
    Gs = np.diag([G1z if d[5] else stiff, G2z if d[6] else stiff])
    return mid, dict(kind="MAT8", G=Q, Gs=Gs, rho=rho)


def _rect_torsion(a: float, b: float, b4: bool = True) -> float:
    """Roark torsion constant of a solid ``a x b`` rectangle (``b4``: with the ``1 - b^4 / 12 a^4`` term)."""
    a, b = max(a, b), min(a, b)
    return a * b ** 3 * (1 / 3 - 0.21 * (b / a) * ((1 - b ** 4 / (12 * a ** 4)) if b4 else 1.0))


def _section_rects(typ: str, d):
    """Solid rectangles ``(y0, y1, z0, z1)`` tiling a PBARL / PBEAML section in the element (y, z) of the NX QRG
    PBARL figures (y = DIM direction of the section height, plane 1; origin arbitrary) and its torsion constant
    ``J``.  Tilings and J as pyNastran ``bdf/cards/properties/bars.py`` (``_section_rectangles_walls``,
    ``section_torsion_constant``: thin-wall open sections ``sum l t^3 / 3`` with NX's segment lengths, BOX1 /
    HAT1 closed cells, H / CHAN1 Roark rectangles; documented there as reproducing NX 2412's hard-coded J);
    CROSS, H, Z, I1 tilings FLAAP's, from the same file's area formulas and DIM names."""
    if typ == "I":
        h, a, b, tw, ta, tb = d
        return ([(0.0, ta, -a / 2, a / 2), (ta, h - tb, -tw / 2, tw / 2), (h - tb, h, -b / 2, b / 2)],
                (a * ta ** 3 + b * tb ** 3 + (h - (ta + tb) / 2) * tw ** 3) / 3)
    if typ == "I1":
        bo, tw, hi, h = d
        tf, bf = (h - hi) / 2, bo + tw
        return ([(-h / 2, -hi / 2, -bf / 2, bf / 2), (-hi / 2, hi / 2, -tw / 2, tw / 2), (hi / 2, h / 2, -bf / 2, bf / 2)],
                (2 * bf * tf ** 3 + (hi + tf) * tw ** 3) / 3)
    if typ == "CHAN":
        b, h, tw, tf = d
        return ([(0.0, h, 0.0, tw), (0.0, tf, tw, b), (h - tf, h, tw, b)],
                (2 * (b - tw / 2) * tf ** 3 + (h - tf) * tw ** 3) / 3)
    if typ == "CHAN1":
        bf, tw, hi, h = d
        tf = (h - hi) / 2
        return ([(0.0, h, 0.0, tw), (0.0, tf, tw, tw + bf), (h - tf, h, tw, tw + bf)],
                2 * _rect_torsion(bf, tf, False) + _rect_torsion(h, tw, False))
    if typ == "CHAN2":
        tu, tb, h, w = d
        return ([(0.0, tb, 0.0, w), (tb, h, 0.0, tu), (tb, h, w - tu, w)],
                (2 * (h - tb / 2) * tu ** 3 + (w - tu) * tb ** 3) / 3)
    if typ in ("T", "T2"):
        b, h, tf, tw = d
        rects = ([(0.0, h - tf, -tw / 2, tw / 2), (h - tf, h, -b / 2, b / 2)] if typ == "T" else    # flange on top
                 [(0.0, tf, -b / 2, b / 2), (tf, h, -tw / 2, tw / 2)])                             # flange at the bottom
        return rects, (b * tf ** 3 + (h - tf / 2) * tw ** 3) / 3
    if typ == "T1":
        hf, bw, tf, tw = d
        return ([(-hf / 2, hf / 2, 0.0, tf), (-tw / 2, tw / 2, -bw, 0.0)], (hf * tf ** 3 + (bw + tf / 2) * tw ** 3) / 3)
    if typ == "L":
        b, h, t1, t2 = d
        return ([(0.0, t1, 0.0, b), (t1, h, 0.0, t2)], ((b - t2 / 2) * t1 ** 3 + (h - t1 / 2) * t2 ** 3) / 3)
    if typ == "HAT":
        h, t, w, wl = d
        return ([(h - t, h, -w / 2, w / 2), (0.0, h - t, -w / 2, -w / 2 + t), (0.0, h - t, w / 2 - t, w / 2),
                 (0.0, t, -w / 2 - wl, -w / 2), (0.0, t, w / 2, w / 2 + wl)],
                ((w - t) + 2 * (h - t) + 2 * (wl + t / 2)) * t ** 3 / 3)
    if typ == "HAT1":
        b1, h, b2, t2, t1 = d
        wm, hm = b2 - t2, h - t2 / 2 - t1 / 2
        J = 4 * (wm * hm) ** 2 / (wm / t2 + wm / t1 + 2 * hm / t2) + (b1 - b2) * (t1 + t2) ** 3 / 3
        return ([(0.0, t1, -b1 / 2, b1 / 2), (t1, t1 + t2, -b1 / 2, -b2 / 2), (t1, t1 + t2, b2 / 2, b1 / 2),
                 (t1, h - t2, -b2 / 2, -b2 / 2 + t2), (t1, h - t2, b2 / 2 - t2, b2 / 2), (h - t2, h, -b2 / 2, b2 / 2)], J)
    if typ == "BOX1":
        a, b, tt, tbt, tr, tl = d                       # width (z), height (y), top, bottom, right, left
        bm, hm = a - (tl + tr) / 2, b - (tt + tbt) / 2
        return ([(b - tt, b, 0.0, a), (0.0, tbt, 0.0, a), (tbt, b - tt, 0.0, tl), (tbt, b - tt, a - tr, a)],
                4 * (bm * hm) ** 2 / (bm / tt + bm / tbt + hm / tl + hm / tr))
    if typ == "CROSS":
        wh, tv, hv, th = d                              # arms (total DIM1, thickness DIM4) on a vertical bar
        return ([(-hv / 2, hv / 2, -tv / 2, tv / 2), (-th / 2, th / 2, tv / 2, tv / 2 + wh / 2),
                 (-th / 2, th / 2, -tv / 2 - wh / 2, -tv / 2)], (hv * tv ** 3 + wh * th ** 3) / 3)
    if typ == "H":
        ww, tf, hf, tw = d                              # two vertical flanges (DIM2 = both thicknesses), web DIM1
        return ([(-hf / 2, hf / 2, ww / 2, ww / 2 + tf / 2), (-hf / 2, hf / 2, -ww / 2 - tf / 2, -ww / 2),
                 (-tw / 2, tw / 2, -ww / 2, ww / 2)],
                2 * _rect_torsion(hf, tf / 2, False) + _rect_torsion(ww, tw, False))
    if typ == "Z":
        bf, tw, hw, h = d                               # top flange to -z, bottom flange to +z of the web
        tf = (h - hw) / 2
        return ([(-h / 2, h / 2, -tw / 2, tw / 2), (hw / 2, h / 2, -tw / 2 - bf, -tw / 2),
                 (-h / 2, -hw / 2, tw / 2, tw / 2 + bf)], (2 * (bf + tw) * tf ** 3 + hw * tw ** 3) / 3)
    raise KeyError(typ)


def _rect_props(rects, where, typ):
    """A, I1 (int y^2), I2 (int z^2), I12 (int y z) about the centroid of a union of rectangles."""
    r = np.asarray(rects, float)
    dy, dz = r[:, 1] - r[:, 0], r[:, 3] - r[:, 2]
    if np.any(dy <= 0) or np.any(dz <= 0):
        raise NastranCardError(f"{where}: TYPE {typ} dimensions give a part of the section with zero or negative "
                               "size (check DIMi)")
    a = dy * dz
    A = float(a.sum())
    yc, zc = (r[:, 0] + r[:, 1]) / 2, (r[:, 2] + r[:, 3]) / 2
    y0, z0 = float(a @ yc) / A, float(a @ zc) / A
    I1 = float(np.sum(dz * dy ** 3 / 12 + a * (yc - y0) ** 2))
    I2 = float(np.sum(dy * dz ** 3 / 12 + a * (zc - z0) ** 2))
    I12 = float(np.sum(a * (yc - y0) * (zc - z0)))
    if abs(I12) < 1e-12 * max(I1, I2):
        I12 = 0.0
    return A, I1, I2, I12


def _section_props(typ: str, dims, where: str):
    """A, I1, I2, J, I12 of a PBARL / PBEAML section (plane 1 = DIM2 / h direction, ``I1 = int y^2 dA``,
    ``I12 = int y z dA`` about the centroid).  ROD, TUBE, BAR, BOX and the symmetric I: closed formulas (section
    axes as the public Altair PBARL figures; the BAR section's beam modes agree with ccx B32R within 0.8 %, not
    run in Nastran).  TUBE2, I (unequal flanges), I1, CHAN, CHAN1, CHAN2, T, T1, T2, L, HAT, HAT1, BOX1, CROSS, H,
    Z: union of rectangles and J of :func:`_section_rects`.  The CBAR axis is the centroid (Nastran: a CBAR has no
    shear-centre offset); a PBEAML on a CBEAM is placed at the shear centre by NX, which FLAAP does not model."""
    dims = [float(x) for x in dims]
    if typ == "ROD":
        r, = dims
        I = np.pi * r ** 4 / 4
        return np.pi * r * r, I, I, 2 * I, 0.0
    if typ in ("TUBE", "TUBE2"):
        ro, ri = dims if typ == "TUBE" else (dims[0], dims[0] - dims[1])
        if not 0.0 <= ri < ro:
            raise NastranCardError(f"{where}: TYPE {typ} needs DIM1 > {'DIM2 >= 0' if typ == 'TUBE' else 'DIM2 > 0'}")
        I = np.pi * (ro ** 4 - ri ** 4) / 4
        return np.pi * (ro * ro - ri * ri), I, I, 2 * I, 0.0
    if typ == "BAR":
        b, h = dims
        a, c = max(b, h), min(b, h)
        J = a * c ** 3 * (1 / 3 - 0.21 * (c / a) * (1 - c ** 4 / (12 * a ** 4)))   # Roark, rectangle
        return b * h, b * h ** 3 / 12, h * b ** 3 / 12, J, 0.0
    if typ == "BOX":
        b, h, t1, t2 = dims
        bi, hi = b - 2 * t2, h - 2 * t1
        J = 2 * t1 * t2 * (b - t2) ** 2 * (h - t1) ** 2 / (t1 * (h - t1) + t2 * (b - t2))   # Bredt
        return b * h - bi * hi, (b * h ** 3 - bi * hi ** 3) / 12, (h * b ** 3 - hi * bi ** 3) / 12, J, 0.0
    if typ == "I":
        h, a, b, tw, ta, tb = dims
        if abs(a - b) <= 1e-12 * max(a, b) and abs(ta - tb) <= 1e-12 * max(ta, tb):
            hw = h - 2 * ta
            return (2 * a * ta + hw * tw, (a * h ** 3 - (a - tw) * hw ** 3) / 12,
                    (2 * ta * a ** 3 + hw * tw ** 3) / 12, (2 * a * ta ** 3 + (h - ta) * tw ** 3) / 3, 0.0)
    if typ not in _NDIM:
        raise NastranCardError(f"{where}: section TYPE {typ} is not supported (supported: {', '.join(_NDIM)}); "
                               "give the section as PBAR / PBEAM properties")
    rects, J = _section_rects(typ, dims)
    A, I1, I2, I12 = _rect_props(rects, where, typ)
    if not J > 0:
        raise NastranCardError(f"{where}: TYPE {typ} dimensions give a torsion constant J <= 0 (check DIMi)")
    return A, I1, I2, J, I12


def _section_shear(typ: str, dims):
    """Transverse-shear area factors ``(K1, K2)`` that Nastran puts on the PBAR / PBEAM it makes of a PBARL /
    PBEAML (UIM 4379, "THE USER SUPPLIED PBARL / PBEAML BULK DATA ENTRIES ARE REPLACED BY THE FOLLOWING PBAR /
    PBEAM ENTRIES" in the f06), ``None`` for a type whose factor is not evidenced in the repository.  K1 belongs
    to plane 1 (``I1``, shear along DIM2), K2 to plane 2.

    * ROD: ``K1 = K2 = 0.9`` (Simcenter 2019.2 ``validation/research/run_2026-12-14/bench_d6/inputs/pyn/
      beam_modes.f06`` PAGE 5, PBAR and PBEAM; with it the 10 modes of that deck agree to 4e-5 %).
    * TUBE: ``K1 = K2 = 0.5`` (MSC 2005.1 ``benchmark_search_2026-12-13/2X_gust/MSC_fmondsp_glider_1cos/
      fmondsp.f06``, all 11 tapered tubes there, ``t / R`` 0.003 .. 0.025); used for ``t / R <= 0.03`` only,
      a thicker wall (not seen in any f06) stays rigid in shear with a notice.
    * BOX (``DIM3 = t1`` top / bottom, ``DIM4 = t2`` side walls, as the area / inertia above): the web area over
      the section, ``K1 = 2 (DIM2 - 2 t1) t2 / A``, ``K2 = 2 (DIM1 - 2 t2) t1 / A``.  Reproduces the 5 digits
      printed for PBEAML BOX 6.0 1.0 0.1 0.1 (``benchmark_search_2026-12-13/3X_maneuver/pyNastran_aerobeam/
      aerobeam.f06``: K1 0.11765, K2 0.85294), BOX 6.0 1.0 0.05 0.05 (0.13043, 0.85507) and the fmondsp BOX
      0.6 0.2 0.0025 0.0025 (0.24528, 0.74843), 0.05 0.5 0.001 0.001 (0.90876, 0.087591).  All evidence has
      ``t1 = t2``: which thickness goes with which clear length for ``t1 != t2`` is FLAAP's reading.

    Effect on the fmondsp glider (MSC f06 modes 7-18, mean |error| of 12 modes): BOX K 0.87 % -> 0.45 %,
    swapping K1 / K2 of the BOX gives 1.00 %; the TUBE K alone moves it from 0.27 % to 0.45 % (the glider's
    tubes are tapered, the f06 prints 0.5 for them, but FLAAP's own taper model may absorb part of it; the
    constant-section ROD of pyNastran beam_modes reproduces to 4e-5 %).  Details:
    ``validation/research/run_2026-12-14/fix_pbarl_k/``."""
    dims = [float(x) for x in dims]
    if typ == "ROD":
        return 0.9, 0.9
    if typ == "TUBE":
        return (0.5, 0.5) if dims[0] - dims[1] <= 0.03 * dims[0] else None      # thin walls only (evidence)
    if typ == "BOX":
        b, h, t1, t2 = dims
        A = b * h - (b - 2 * t2) * (h - 2 * t1)
        return 2 * (h - 2 * t1) * t2 / A, 2 * (b - 2 * t2) * t1 / A
    return None


_NDIM = {"ROD": 1, "TUBE": 2, "TUBE2": 2, "BAR": 2, "BOX": 4, "I": 6, "I1": 4, "CHAN": 4, "CHAN1": 4, "CHAN2": 4,
         "T": 4, "T1": 4, "T2": 4, "L": 4, "HAT": 4, "HAT1": 5, "BOX1": 6, "CROSS": 4, "H": 4, "Z": 4}
_SC_OFFSET = ("I", "CHAN", "CHAN1", "CHAN2", "T", "T1", "T2", "L", "HAT", "HAT1", "BOX1")   # shear centre != centroid


_PKEYS = ("A", "I1", "I2", "I12", "J", "nsm")


def _check_sections(deck):
    """A section with a negative area, moment of inertia or thickness (a sign slip) would only show later, as a
    singular or indefinite stiffness matrix."""
    names = {"A": "area A", "I1": "moment of inertia I1", "I2": "moment of inertia I2", "J": "torsion constant J",
             "t": "thickness T"}

    def look(card, rec, keys):
        for k in keys:
            if (rec.get(k) or 0.0) < 0:
                raise NastranCardError(f"{card}: the {names[k]} is {rec[k]:g}; it cannot be negative")

    for pid, p in deck.pbar.items():
        look(f"{p['card']} {pid}", p, ("A", "I1", "I2", "J"))
    for pid, p in deck.prod.items():
        look(f"PROD {pid}", p, ("A", "J"))
    for r in deck.rods:
        look(f"CONROD {r['eid']}", r, ("A", "J"))
    for pid, p in deck.pshell.items():
        look(f"PSHELL {pid}", p, ("t",))
    for pid, p in deck.pcomp.items():
        for i, ply in enumerate(p["plies"], 1):
            look(f"{p['card']} {pid}, ply {i}", {"t": ply[1]}, ("t",))


def _pbeam(d, where):
    """PBEAM -> pbar-like dict; a tapered beam (stations ``SO X/XB A I1 I2 I12 J NSM``) also gets ``stations``
    ``[(x/xb, {A, I1, I2, I12, J, nsm}), ...]`` from end A (0) to end B (1); blank station fields take the
    end-A value (FLAAP choice, not checked against Nastran).  Constant offsets and NSI are supported on prismatic beams. Warping is rejected."""
    d = _pad(d, 16)
    vals = dict(A=_f(d[2]), I1=_f(d[3]), I2=_f(d[4]), I12=_f(d[5]), J=_f(d[6]), nsm=_f(d[7]))
    so_kw = ("YES", "YESA", "NO")
    i = 8 if d[8].upper() in so_kw else 16                          # end-A stress line C1..F2 present
    stations, pts_b = [(0.0, dict(vals))], None
    while i < len(d) and d[i].upper() in so_kw:
        so = d[i].upper()
        st = _pad(d[i:i + 8], 8)
        x = _f(st[1])
        if not stations[-1][0] < x <= 1.0 + 1e-9:
            raise NastranCardError(f"{where}: PBEAM station X/XB {st[1]} not increasing in (0, 1]")
        stations.append((min(x, 1.0), {key: (_f(st[k]) if st[k] else vals[key])
                                       for k, key in zip(range(2, 8), _PKEYS)}))
        if so == "YES" and x >= 1.0 - 1e-9:                         # end B has recovery points of its own
            pts_b = _point_pairs(d[i + 8:i + 16])
        i += 16 if so == "YES" else 8
    if len(stations) > 1 and stations[-1][0] < 1.0 - 1e-9:
        raise NastranCardError(f"{where}: the last PBEAM station must be end B (X/XB = 1.0)")
    taper = any(not np.isclose(s[key], vals[key], rtol=1e-12, atol=0.0) for _, s in stations for key in _PKEYS)
    tail = _pad(d[i:], 16)
    if any(x.strip() for x in d[i + 16:]):
        raise NastranCardError(f"{where}: PBEAM continuation layout not understood")
    k1 = _f(tail[0]) if tail[0] else 1.0
    k2 = _f(tail[1]) if tail[1] else 1.0
    bad = [n for n, x in zip(("S1", "S2", "CW(A)", "CW(B)"), tail[2:4]+tail[6:8]) if x and _f(x)]
    if bad:
        raise NastranCardError(f"{where}: unsupported PBEAM fields {bad}")
    def pair(i):
        a = _f(tail[i]) if tail[i] else 0.
        return a, _f(tail[i+1]) if tail[i+1] else a
    def offset(i):
        a = tuple(_f(x) if x else 0. for x in tail[i:i+2])
        b = tuple(_f(x) if x else v for x,v in zip(tail[i+2:i+4], a))
        if a != b:
            raise NastranCardError(f"{where}: varying PBEAM offsets are unsupported")
        return a
    neutral, nsm_ctr = offset(12), offset(8)
    nsi, nsi_b = pair(4)
    if nsi != nsi_b or nsi < 0 or (taper and any((*neutral,*nsm_ctr,nsi))):
        raise NastranCardError(f"{where}: use constant-section PBEAM with constant non-negative NSI and offsets")
    pts = None if d[8].upper() in so_kw else _point_pairs(d[8:16])
    out = dict(card="PBEAM", points=pts, mid=int(d[1]), A=vals["A"], I1=vals["I1"], I2=vals["I2"], J=vals["J"],
               nsm=vals["nsm"], I12=vals["I12"], K1=k1, K2=k2, neutral=neutral, nsm_ctr=nsm_ctr, NSI=nsi)
    if pts is not None and pts_b is not None and len(pts_b) == len(pts):
        out["points_b"] = pts_b
    if taper:
        xs = np.array([s[0] for s in stations])
        tab = {key: np.array([s[1][key] for s in stations]) for key in _PKEYS}
        out["stations"] = stations
        out["prop_at"] = lambda s: {key: float(np.interp(s, xs, tab[key])) for key in _PKEYS}  # linear (FLAAP)
    return out


def _pbarl(name, d, where):
    d = _pad(d, 9)
    group, typ = d[2].upper(), d[3].upper()
    if group not in ("", "MSCBML0"):
        raise NastranCardError(f"{where}: GROUP {group} is not supported (only MSCBML0 sections)")
    if typ not in _NDIM:
        return dict(card=name, mid=int(d[1]), type=typ, bad=True)
    n = _NDIM[typ]
    dims = _pad(d[8:], n + 1)
    dv = [_f(x) for x in dims[:n]]
    A, I1, I2, J, I12 = _section_props(typ, dv, where)
    nsm = _f(dims[n])
    k = _section_shear(typ, dv)
    out = dict(card=name, mid=int(d[1]), type=typ, dims=dv, A=A, I1=I1, I2=I2, J=J, nsm=nsm, I12=I12,
               K1=k[0] if k else None, K2=k[1] if k else None)
    if k is None:
        thick = " (wall / outer radius > 0.03)" if typ == "TUBE" else ""
        _fwarn(f"{where}: TYPE {typ}{thick}: Nastran replaces a PBARL / PBEAML by a PBAR / PBEAM with transverse-shear "
               "factors K1 / K2 (f06 UIM 4379); the value for this type is not known to FLAAP, which takes it rigid "
               "in shear (a short, deep beam comes out too stiff)", notice=True, stacklevel=4)
    if name == "PBEAML" and typ in _SC_OFFSET and not (typ == "I" and dv[1] == dv[2] and dv[4] == dv[5]):
        _fwarn(f"{where}: TYPE {typ} is not symmetric: the shear centre is off the centroid.  NX puts a CBEAM's axis "
               "(GA-GB) on the shear centre; FLAAP uses the centroidal properties on the axis without that offset "
               "(bending-torsion coupling of the offset not modelled)", stacklevel=4)
    if name == "PBEAML":                                       # stations: SO X/XB DIM1..DIMn NSM
        d0 = [_f(x) for x in dims[:n]]
        stations = [(0.0, d0, nsm)]
        rest = d[8 + n + 1:]
        g = n + 3
        for s in range(0, len(rest), g):
            st = _pad(rest[s:s + g], g)
            if not any(x.strip() for x in st):
                continue
            x = _f(st[1])
            if not stations[-1][0] < x <= 1.0 + 1e-9:
                raise NastranCardError(f"{where}: PBEAML station X/XB {st[1]} not increasing in (0, 1]")
            stations.append((min(x, 1.0), [_f(st[2 + k]) if st[2 + k] else d0[k] for k in range(n)],
                             _f(st[2 + n]) if st[2 + n] else nsm))
        if len(stations) > 1 and stations[-1][0] < 1.0 - 1e-9:
            raise NastranCardError(f"{where}: the last PBEAML station must be end B (X/XB = 1.0)")
        if any(not np.allclose(dm, d0, rtol=1e-12, atol=0.0) or ns != nsm for _, dm, ns in stations):
            xs = np.array([s[0] for s in stations])
            dm = np.array([s[1] for s in stations])
            ns = np.array([s[2] for s in stations])

            def at(s, typ=typ, xs=xs, dm=dm, ns=ns):          # dimensions interpolated linearly (FLAAP choice)
                dd = [float(np.interp(s, xs, dm[:, k])) for k in range(dm.shape[1])]
                a, i1, i2, j, i12 = _section_props(typ, dd, where)
                q = dict(A=a, I1=i1, I2=i2, I12=i12, J=j, nsm=float(np.interp(s, xs, ns)))
                kk = _section_shear(typ, dd)                    # BOX: K follows the dimensions along the taper
                if kk:
                    q["K1"], q["K2"] = kk
                return q
            out["prop_at"] = at
            out["dims_b"] = [float(np.interp(1.0, xs, dm[:, k])) for k in range(dm.shape[1])]
    return out


def _bar_flag(s, where) -> int:
    """Integer in field 9 of a CBAR / BAROR: the orientation flag F of the old NASTRAN format (before OFFT took the
    field): ``1`` X1, X2, X3 are the components of the orientation vector, ``2`` X1 is the grid G0.  Evidence: the
    MSC QRG still conditions the G0 / vector choice on "field 9 is blank" (CBAR Remark 5: 2013.1 p.1449, 2022.1
    p.1465, ``validation/research/benchmark_search_R3/D3/``); NASTRAN-95's User's Manual writes ``CBAR 1 10 1 2
    _ 1.0 _ 1`` (``benchmark_search_2026-12-14/D3/NASTRAN95_um/INTR.TXT`` line 5939); MSC Nastran 2020 runs the
    MSC test deck pt145 (``CBAR .. .0 .0 1.0 1``) and its bending modes agree with FLAAP's reading of F = 1 to
    1e-5 (``tests/test_nastran_fe.py``).  The offsets then are in the grids' displacement frames (OFFT GGG)."""
    f = int(s)
    if f not in (1, 2):
        raise NastranCardError(f"{where}: field 9 = {f}: OFFT is a character code (GGG, BGG, ...) and the old "
                               "orientation flag F is 1 (X1-X3 a vector) or 2 (X1 is grid G0)",
                               advice="write OFFT as letters (blank = GGG), or F as 1 / 2")
    return f


def _point_pairs(f):
    """Stress recovery points ``[(y, z), ...]`` of the PBAR / PBEAM fields C1, C2 ... F1, F2; None when all blank."""
    f = _pad(list(f), 8)
    return [(_f(f[i]), _f(f[i + 1])) for i in range(0, 8, 2)] if any(x.strip() for x in f) else None


def _stress_points(p, s):
    """Section points (y, z) from the centroid at end A (``s`` 0) or B (1) for the extreme fibre stress: the
    recovery points of a PBAR / PBEAM, the corners (round sections: 16 points) of a PBARL / PBEAML; None: unknown."""
    if p.get("points") is not None:
        return p.get("points_b", p["points"]) if s else p["points"]
    typ = p.get("type")
    if typ is None:
        return None
    d = p["dims_b"] if s and "dims_b" in p else p["dims"]
    if typ in ("ROD", "TUBE", "TUBE2"):
        a = np.arange(16) * np.pi / 8
        return np.c_[np.cos(a), np.sin(a)] * d[0]
    if typ in ("BAR", "BOX"):
        return [(i * d[1] / 2, j * d[0] / 2) for i in (-1, 1) for j in (-1, 1)]
    r = np.asarray(_section_rects(typ, d)[0], float)
    a = (r[:, 1] - r[:, 0]) * (r[:, 3] - r[:, 2])
    y0, z0 = a @ (r[:, 0] + r[:, 1]) / 2 / a.sum(), a @ (r[:, 2] + r[:, 3]) / 2 / a.sum()
    return [(y - y0, z - z0) for q in r for y in q[:2] for z in q[2:]]


def _genel(d, where) -> dict:
    """GENEL fields -> ``dict(eid, ui [(g, c)], ud [(g, c)], K (m, m) stiffness of the UI, S (m, n))``.

    MSC QRG GENEL: ``EID, blank, UI1 CI1 UI2 CI2 ...``, then ``UD, blank, UD1 CD1 ...`` (optional), then ``K``
    or ``Z`` and the lower triangle of the m x m stiffness / flexibility matrix by columns (KZ11, KZ21, ...,
    KZm1, KZ22, ...), then ``S`` and the m x n matrix by rows (S11, S12, ..., S1n, S21, ...).  ``Z`` is inverted
    here; the element stiffness on ``[u_i; u_d]`` is ``[[K, -K S], [-S^T K, S^T K S]]``."""
    toks = [x.strip() for x in d[1:] if x.strip()]
    up = [t.upper() for t in toks]
    kw = [k for k in ("UD", "K", "Z", "S") if k in up]
    if ("K" in kw) == ("Z" in kw):
        raise NastranCardError(f"{where}: GENEL needs exactly one of the keywords K (stiffness) or Z (flexibility)")
    kz = "K" if "K" in kw else "Z"
    i_ud = up.index("UD") if "UD" in up else None
    i_kz = up.index(kz)
    i_s = up.index("S") if "S" in up else None
    if (i_ud is not None and i_ud > i_kz) or (i_s is not None and i_s < i_kz):
        raise NastranCardError(f"{where}: GENEL keywords out of order (UD before {kz}, S after it)")
    ui_t = toks[:i_ud if i_ud is not None else i_kz]
    ud_t = toks[i_ud + 1:i_kz] if i_ud is not None else []
    kz_t = toks[i_kz + 1:i_s if i_s is not None else len(toks)]
    s_t = toks[i_s + 1:] if i_s is not None else []
    if len(ui_t) % 2 or len(ud_t) % 2 or not ui_t:
        raise NastranCardError(f"{where}: GENEL UI / UD must be (grid, component) pairs")
    ui = [(int(ui_t[k]), int(ui_t[k + 1])) for k in range(0, len(ui_t), 2)]
    ud = [(int(ud_t[k]), int(ud_t[k + 1])) for k in range(0, len(ud_t), 2)]
    m, n = len(ui), len(ud)
    if len(kz_t) != m * (m + 1) // 2:
        raise NastranCardError(f"{where}: GENEL {kz} has {len(kz_t)} values; {m} UI components need "
                               f"m(m+1)/2 = {m * (m + 1) // 2}")
    if len(s_t) != m * n:
        raise NastranCardError(f"{where}: GENEL S has {len(s_t)} values; {m} UI x {n} UD components need {m * n}")
    A = np.zeros((m, m))
    k = 0
    for j in range(m):                       # lower triangle by columns
        for i in range(j, m):
            A[i, j] = A[j, i] = _f(kz_t[k])
            k += 1
    if kz == "Z":
        try:
            A = np.linalg.inv(A)
        except np.linalg.LinAlgError:
            raise NastranCardError(f"{where}: GENEL flexibility matrix Z is singular") from None
        A = 0.5 * (A + A.T)
    S = np.array([_f(x) for x in s_t]).reshape(m, n) if n else np.zeros((m, 0))
    return dict(eid=int(d[0]), ui=ui, ud=ud, K=A, S=S)


def read_fe_deck(path: str) -> NastranDeck:
    """All cards of a run deck / bulk file (INCLUDEs followed) that :func:`build_nastran_fe` uses, plus the
    card classes (``unsupported``, ``skipped``, ``load_other``)."""
    path = str(path)
    bm = read_bulk(path)
    missing: list = []
    pre, lines, begun = _deck_lines(path, missing)
    deck = NastranDeck(path=path, grids=bm.grids, frames=bm.frames, shells={"quad": [], "tri": []},
                       cd=dict(bm.cd), has_case=begun, unresolved=dict(bm.unresolved), missing_includes=missing)
    above, subs = {}, []                          # case control above the first SUBCASE applies to every subcase
    for ln in pre:
        if _SUBCASE.match(ln):
            deck.n_subcases += 1
            sm = re.match(r"\s*SUBCASE\s*=?\s*(\d+)", ln, re.I)
            subs.append({"id": int(sm.group(1)) if sm else deck.n_subcases})
        m = _CASE_BAD.match(ln)
        if m:
            raise NastranCardError(f"the case control line '{ln.strip()[:60]}' selects {m.group(2)!r}: "
                                   f"{m.group(1).upper()} needs a set number")
        m = _CASE.match(ln)
        if m:
            deck.case.setdefault(m.group(1).lower(), int(m.group(2)))
            (subs[-1] if subs else above)[m.group(1).lower()] = int(m.group(2))
    deck.subcases = [{**above, **s} for s in subs] or ([{"id": 1, **above}] if above else [])
    base = os.path.basename(path)
    grid_ps, grdset_ps = {}, ""
    cards = list(_tokenize(lines))
    again = repeated_card((name, d) for name, d, _ in cards)
    if again:
        raise NastranCardError(again)
    for name, d, head in cards:
        cls = card_class(name) if name != "?" else "unsupported"
        if cls == "irrelevant":
            deck.skipped[name] = deck.skipped.get(name, 0) + 1
            if name in _REDUCTION:
                deck.reduction.append((name, list(d)))
            if name.startswith("MAT") and d and _is_int(d[0] or "x"):
                deck.mat_card.setdefault(int(d[0]), name)
            continue
        if cls == "unsupported":
            key = name if name != "?" else head
            deck.unsupported[key] = deck.unsupported.get(key, 0) + 1
            continue
        if cls == "load":
            sid = _int0(d[0]) if d else 0
            deck.load_other.setdefault(sid, Counter())[name] += 1
            continue
        where = f"{base}: {name} {d[0] if d else ''}"
        try:
            if name == "GRID":
                d = _pad(d, 7)
                grid_ps[int(d[0])] = d[6]
            elif name == "GRDSET":
                grdset_ps = _pad(d, 7)[6]
            elif name in _QUADS or name in _TRIS:
                nn = 4 if name in _QUADS else 3
                d = _pad(d, 14)
                eid = int(d[0])
                th = d[2 + nn]
                mcid, theta = (int(th), 0.0) if th and _is_int(th) else (None, _f(th))
                zo = _f(d[3 + nn])
                tflag = _int0(d[9])
                tc = d[10:10 + nn]
                tc = None if not any(tc) else tuple(_f(x) if x else None for x in tc)
                deck.shells["quad" if nn == 4 else "tri"].append(
                    (eid, int(d[1]) if d[1] else eid, tuple(int(x) for x in d[2:2 + nn]), theta, mcid, zo, tflag, tc))
            elif name == "PSHELL":
                d = _pad(d, 11)
                deck.pshell[int(d[0])] = dict(
                    mid1=_int0(d[1]), t=_f(d[2]), mid2=_int0(d[3]), bend=_f(d[4]) if d[4] else 1.0,
                    mid3=_int0(d[5]), ts=_f(d[6]) if d[6] else 0.833333, nsm=_f(d[7]), mid4=_int0(d[10]))
            elif name in ("PCOMP", "PCOMPG"):
                d = _pad(d, 8)
                plies, prev = [], (None, None)
                if name == "PCOMP":
                    groups = [_pad(d[k:k + 4], 4) for k in range(8, len(d), 4)]
                else:
                    groups = [_pad(d[k + 1:k + 5], 4) for k in range(8, len(d), 8) if d[k].strip()]
                for g in groups:
                    if not any(x.strip() for x in g):
                        continue
                    mid = int(g[0]) if g[0] else prev[0]
                    t = _f(g[1]) if g[1] else prev[1]
                    if mid is None or t is None:
                        raise ValueError("first ply needs MID and T")
                    plies.append((mid, t, _f(g[2])))
                    prev = (mid, t)
                if not plies:
                    raise ValueError("no plies")
                deck.pcomp[int(d[0])] = dict(card=name, z0=_f(d[1]) if d[1] else None, nsm=_f(d[2]),
                                             lam=d[7].upper(), plies=plies)
            elif name == "MAT1":
                mid, m = _mat1(d, path)
                deck.mats[mid] = m
                deck.mat_card[mid] = name
            elif name == "MAT2":
                d = _pad(d, 8)
                G = _mat2_G(d)
                deck.mats[int(d[0])] = dict(kind="MAT2", G=G, Gs=np.array([[G[0, 0], G[0, 1]], [G[0, 1], G[1, 1]]]),
                                            rho=_f(d[7]))
                deck.mat_card[int(d[0])] = name
            elif name == "MAT8":
                mid, m = _mat8(d)
                deck.mats[mid] = m
                deck.mat_card[mid] = name
            elif name in _SOLIDS:
                nmax = {"CHEXA": 20, "CPENTA": 15, "CTETRA": 10}[name]
                d = _pad(d, 2 + nmax)
                if any(x.strip() for x in d[2 + nmax:]):
                    raise ValueError(f"more than {nmax} grids")
                deck.solids.append((name, int(d[0]), int(d[1]) if d[1] else int(d[0]),
                                    tuple(_int0(x) for x in d[2:2 + nmax])))
            elif name == "PSOLID":
                d = _pad(d, 7)
                deck.psolid[int(d[0])] = dict(mid=int(d[1]), cordm=d[2].strip(), fctn=d[6].strip().upper())
            elif name == "CSHEAR":
                d = _pad(d, 6)
                deck.shear.append((int(d[0]), int(d[1]) if d[1] else int(d[0]), tuple(int(x) for x in d[2:6])))
            elif name == "PSHEAR":
                d = _pad(d, 6)
                if any(d[k] and _f(d[k]) != 0.0 for k in (4, 5)):
                    raise NastranCardError(f"{where}: PSHEAR F1 / F2 (extensional stiffening of the panel edges) "
                                           "are not supported (model the edge members as CROD / CBAR)")
                deck.pshear[int(d[0])] = dict(mid=int(d[1]), t=_f(d[2]), nsm=_f(d[3]))
            elif name == "CONM2":
                d = _pad(d, 14)
                I11, I21, I22, I31, I32, I33 = (_f(x) for x in d[8:14])
                J = np.array([[I11, -I21, -I31], [-I21, I22, -I32], [-I31, -I32, I33]])
                deck.conm2.append(dict(eid=int(d[0]), g=int(d[1]), cid=_int0(d[2]), m=_f(d[3]),
                                       x=np.array([_f(x) for x in d[4:7]]), J=J))
                if not deck.conm2[-1]["m"] and not J.any():
                    _fwarn(f"{where}: neither a mass nor an inertia is given; the card adds nothing", stacklevel=2)
            elif name == "CONM1":
                d = _pad(d, 24)
                M = np.zeros((6, 6))
                k = 3
                for i in range(6):
                    for j in range(i + 1):
                        M[i, j] = M[j, i] = _f(d[k])
                        k += 1
                deck.conm1.append(dict(eid=int(d[0]), g=int(d[1]), cid=_int0(d[2]), M=M))
            elif name == "RBE2":
                gm = [x for x in d[3:] if x]
                if gm and not re.fullmatch(r"\d+", gm[-1]):          # ALPHA, TREF: thermal expansion
                    while gm and not re.fullmatch(r"\d+", gm[-1]) and np.isfinite(_f(gm[-1])):
                        gm.pop()
                gm = [int(x) for x in gm]
                if not _comps(d[2]) or not gm:
                    raise NastranCardError(f"{where}: the {'components (CM)' if gm else 'dependent grids'} are missing, "
                                           "so the element would connect nothing",
                                           advice="An RBE2 needs GN, CM (digits 1 to 6) and at least one grid.",
                                           hint="RBE2, 1000, 336, 123456, 335, 337")
                deck.rbe2.append((int(d[0]), int(d[1]), _comps(d[2]), gm))
            elif name == "RBE3":
                toks = [x for x in d[1:] if x != ""]
                ref, refc, rest = int(toks[0]), _comps(toks[1]), toks[2:]
                if any(t.upper() == "UM" for t in rest):
                    raise NastranCardError(f"{where}: RBE3 UM (dependent DOFs moved to the independent grids) is "
                                           "not supported")
                for kw in ("ALPHA", "TREF"):                       # thermal fields: no effect on K / M
                    up = [t.upper() for t in rest]
                    if kw in up:
                        k = up.index(kw)
                        rest = rest[:k] + rest[k + 2:]
                groups, cur = [], None
                for t in rest:
                    if "." in t or "E" in t.upper():                      # a weight starts a group
                        cur = [_f(t), None, []]
                        groups.append(cur)
                    elif cur is not None and cur[1] is None:
                        cur[1] = _comps(t)
                    elif cur is not None:
                        cur[2].append(int(t))
                deck.rbe3.append((int(d[0]), ref, refc, groups))
            elif name == "RBE1":
                toks = [x for x in d[1:] if x != ""]
                up = [t.upper() for t in toks]
                if "ALPHA" in up:                                  # thermal expansion: no effect on K / M
                    toks, up = toks[:up.index("ALPHA")], up[:up.index("ALPHA")]
                k = up.index("UM") if "UM" in up else len(toks)
                ind, dep_ = toks[:k], toks[k + 1:]
                if len(ind) % 2 or len(dep_) % 2 or not dep_:
                    raise NastranCardError(f"{where}: RBE1 needs (grid, components) pairs before and after 'UM'")
                deck.rbe1.append((int(d[0]), [(int(ind[i]), _comps(ind[i + 1])) for i in range(0, len(ind), 2)],
                                  [(int(dep_[i]), _comps(dep_[i + 1])) for i in range(0, len(dep_), 2)]))
            elif name == "RBAR":
                d = _pad(d, 7)
                deck.rbar.append((int(d[0]), int(d[1]), int(d[2]), d[3], d[4], d[5], d[6]))
            elif name in ("CBAR", "CBEAM"):
                d = _pad(d, 18)
                oflag = None
                if name == "CBAR" and _is_int(d[7] or "x"):              # old orientation flag F (see _bar_flag)
                    offt, bit, oflag = "", 0.0, _bar_flag(d[7], where)
                elif name == "CBAR" or re.search(r"[A-Za-z]", d[7] or ""):
                    offt, bit = d[7].upper(), 0.0
                else:
                    offt, bit = "", _f(d[7])
                if bit != 0.0:
                    raise NastranCardError(f"{where}: CBEAM BIT (built-in twist) is not supported")
                sa_sb = [x for x in (d[16:18] if name == "CBEAM" else []) if x and _int0(x) != 0]
                if sa_sb:
                    raise NastranCardError(f"{where}: CBEAM warping scalar points SA / SB are not supported")
                deck.bars.append(dict(card=name, eid=int(d[0]), pid=d[1], ga=int(d[2]), gb=int(d[3]),
                                      orient=d[4:7], offt=offt, oflag=oflag, pa=d[8], pb=d[9],
                                      wa=np.array([_f(x) for x in d[10:13]]), wb=np.array([_f(x) for x in d[13:16]])))
            elif name == "BAROR":
                d = _pad(d, 8)
                if _is_int(d[7] or "x"):
                    deck.baror = dict(pid=d[1], orient=d[4:7], offt="", oflag=_bar_flag(d[7], where))
                else:
                    deck.baror = dict(pid=d[1], orient=d[4:7], offt=d[7].upper())
            elif name == "PBAR":
                d = _pad(d, 19)
                deck.pbar[int(d[0])] = dict(card="PBAR", mid=int(d[1]), A=_f(d[2]), I1=_f(d[3]), I2=_f(d[4]),
                                            J=_f(d[5]), nsm=_f(d[6]), K1=_f(d[16]) if d[16] else None,
                                            K2=_f(d[17]) if d[17] else None, I12=_f(d[18]),
                                            points=_point_pairs(d[8:16]))
            elif name == "PBEAM":
                deck.pbar[int(d[0])] = _pbeam(d, where)
            elif name in ("PBARL", "PBEAML"):
                deck.pbar[int(d[0])] = _pbarl(name, d, where)
            elif name == "CROD":
                d = _pad(d, 4)
                deck.rods.append(dict(eid=int(d[0]), pid=int(d[1]) if d[1] else int(d[0]), ga=int(d[2]),
                                      gb=int(d[3])))
            elif name == "PROD":
                d = _pad(d, 6)
                deck.prod[int(d[0])] = dict(mid=int(d[1]), A=_f(d[2]), J=_f(d[3]), nsm=_f(d[5]))
            elif name == "CONROD":
                d = _pad(d, 8)
                deck.rods.append(dict(eid=int(d[0]), ga=int(d[1]), gb=int(d[2]), mid=int(d[3]), A=_f(d[4]),
                                      J=_f(d[5]), nsm=_f(d[7])))
            elif name in ("CELAS1", "CELAS2", "CMASS1", "CMASS2"):
                d = _pad(d, 6)
                rec = dict(card=name, eid=int(d[0]), g1=_int0(d[2]), c1=_int0(d[3]), g2=_int0(d[4]),
                           c2=_int0(d[5]))
                if name.endswith("1"):
                    rec["pid"] = int(d[1]) if d[1] else int(d[0])
                else:
                    rec["value"] = _f(d[1])
                (deck.springs if name.startswith("CELAS") else deck.cmass).append(rec)
            elif name == "GENEL":
                deck.genel.append(_genel(d, where))
            elif name in ("PELAS", "PMASS"):
                step = 4 if name == "PELAS" else 2
                for k in range(0, len(d), step):
                    if d[k].strip():
                        (deck.pelas if name == "PELAS" else deck.pmass)[int(d[k])] = _f(_pad(d, k + 2)[k + 1])
            elif name == "CBUSH":
                d = _pad(d, 13)
                deck.bush.append(dict(eid=int(d[0]), pid=int(d[1]) if d[1] else int(d[0]), ga=int(d[2]),
                                      gb=_int0(d[3]), orient=d[4:7], cid=_int0(d[7]) if d[7] else None,
                                      s=_f(d[8]) if d[8] else 0.5, ocid=_int0(d[9]) if d[9] else -1))
            elif name == "PBUSH":
                vals = {}
                for k in range(1, len(d), 8):
                    kw = d[k].strip().upper()
                    if not kw:
                        continue
                    if kw not in ("K", "B", "GE", "RCV", "M"):
                        raise NastranCardError(f"{where}: PBUSH keyword {kw} is not supported")
                    vals[kw] = [_f(x) for x in _pad(d[k + 1:k + 7], 6)]
                if any(vals.get("M", [0.0])):
                    raise NastranCardError(f"{where}: PBUSH mass (M) is not supported (use CONM2)")
                deck.pbush[int(d[0])] = vals.get("K", [0.0] * 6)
                if any(vals.get("B", [0.0])):
                    deck.pbush_b[int(d[0])] = vals["B"]
            elif name in ("CDAMP1", "CDAMP2"):
                d = _pad(d, 6)
                rec = dict(card=name, eid=int(d[0]), g1=_int0(d[2]), c1=_int0(d[3]), g2=_int0(d[4]),
                           c2=_int0(d[5]))
                if name == "CDAMP1":
                    rec["pid"] = int(d[1]) if d[1] else int(d[0])
                else:
                    rec["value"] = _f(d[1])
                deck.dampers.append(rec)
            elif name == "PDAMP":
                for k in range(0, len(d), 2):
                    if d[k].strip():
                        deck.pdamp[int(d[k])] = _f(_pad(d, k + 2)[k + 1])
            elif name == "CVISC":
                d = _pad(d, 4)
                deck.visc.append(dict(eid=int(d[0]), pid=int(d[1]) if d[1] else int(d[0]), ga=int(d[2]),
                                      gb=int(d[3])))
            elif name == "PVISC":
                for k in range(0, min(len(d), 6), 3):                 # PID1 CE1 CR1 PID2 CE2 CR2
                    if d[k].strip():
                        q = _pad(d[k:k + 3], 3)
                        deck.pvisc[int(q[0])] = (_f(q[1]), _f(q[2]))
            elif name == "SPC":
                d = _pad(d, 7)
                for k in (1, 4):
                    if d[k]:
                        deck.spc.setdefault(int(d[0]), []).append((int(d[k]), _comps(d[k + 1])))
                        if d[k + 2] and _f(d[k + 2]) != 0.0:
                            deck.spc_val[int(d[0])] = True
            elif name == "SPC1":
                c = _comps(d[1])
                ids = [x for x in d[2:] if x]
                if not ids or not c:
                    _fwarn(f"{where}: no {'components' if ids else 'grids'} are given; the card holds nothing",
                           stacklevel=2)
                up = [x.upper() for x in ids]
                if "THRU" in up:
                    if len(ids) != 3 or up[1] != "THRU":
                        raise NastranCardError(f"{where}: SPC1 with THRU must have the form 'G1 THRU G2' (got "
                                               f"{' '.join(ids)})")
                    ids = list(range(int(ids[0]), int(ids[2]) + 1))
                deck.spc.setdefault(int(d[0]), []).extend((int(g), c) for g in ids)
            elif name in ("SPCADD", "MPCADD"):
                getattr(deck, name.lower()).setdefault(int(d[0]), []).extend(int(x) for x in d[1:] if x)
            elif name == "MPC":
                terms = []
                for l0 in range(0, len(d), 8):
                    for off in (1, 4):
                        t = _pad(d[l0 + off:l0 + off + 3], 3)
                        if t[0]:
                            terms.append((int(t[0]), _int0(t[1]), _f(t[2])))
                deck.mpc.setdefault(int(d[0]), []).append(terms)
            elif name in ("FORCE", "MOMENT"):
                d = _pad(d, 7)
                v = _f(d[3]) * np.array([_f(x) for x in d[4:7]])
                getattr(deck, name.lower()).setdefault(int(d[0]), []).append((int(d[1]), _int0(d[2]), v))
            elif name == "GRAV":
                d = _pad(d, 6)
                deck.grav[int(d[0])] = (_int0(d[1]), _f(d[2]) * np.array([_f(x) for x in d[3:6]]))
            elif name == "LOAD":
                toks = [x for x in d if x != ""]
                deck.load[int(toks[0])] = (_f(toks[1]), [(_f(toks[k]), int(float(toks[k + 1])))
                                                          for k in range(2, len(toks) - 1, 2)])
            elif name == "EIGRL":
                d = _pad(d, 4)
                deck.eigrl[int(d[0])] = _int0(d[3]) if d[3] else None
            elif name == "EIGR":
                d = _pad(d, 6)
                deck.eigrl[int(d[0])] = _int0(d[5]) if d[5] else None
            elif name == "PARAM" and d:
                deck.params[d[0].upper()] = d[1] if len(d) > 1 else ""
        except NastranCardError:
            raise
        except (ValueError, IndexError, TypeError) as exc:
            raise NastranCardError(f"{where}: cannot read the card ({exc}); fields {_number_list(list(d[:16]))}") from None
    for g, s in grid_ps.items():
        c = _comps(s or grdset_ps)
        if c:
            deck.ps[g] = c
    _check_sections(deck)
    sus = {mid: m["suspect"] for mid, m in deck.mats.items() if m.get("suspect")}
    if sus:
        mid0 = next(iter(sus))
        _fwarn(f"{base}: MAT1 {_number_list(list(sus), 8)}: unreasonable E, G or NU (MAT1 {mid0}: "
               f"{'; '.join(sus[mid0])}).  Nastran warns about the same (NX USER WARNING 2251, MSC 9994: "
               "unreasonable or inconsistent values) and runs with the values as given; so does FLAAP.  Check the "
               "material card if this is not intended", stacklevel=2)
    odd = {mid: m["independent_g"] for mid, m in deck.mats.items() if m.get("independent_g")}
    if odd:
        mid0 = next(iter(odd))
        _fwarn(f"{base}: MAT1 {_number_list(list(odd), 8)}: E, G and NU are all given and E != 2 (1 + NU) G "
               f"(MAT1 {mid0}: {odd[mid0]}); used as given (G for shear, E and NU for the plane-stress matrix), "
               "as Nastran does", notice=True, stacklevel=2)
    return deck


# ------------------------------------------------------------------ section stiffness in element frames
def _rot3(G, th):
    """Plane-stress matrix ``G`` (..,3,3) of the material frame -> element frame, material axis 1 at angle
    ``th`` [rad] from the element x axis (engineering shear strain)."""
    c, s = np.cos(th), np.sin(th)
    T = np.zeros(th.shape + (3, 3))
    T[..., 0, 0], T[..., 0, 1], T[..., 0, 2] = c * c, s * s, c * s
    T[..., 1, 0], T[..., 1, 1], T[..., 1, 2] = s * s, c * c, -c * s
    T[..., 2, 0], T[..., 2, 1], T[..., 2, 2] = -2 * c * s, 2 * c * s, c * c - s * s
    return np.einsum("eki,ekl,elj->eij", T, G, T)


def _rot2(Gs, th):
    c, s = np.cos(th), np.sin(th)
    R = np.zeros(th.shape + (2, 2))
    R[..., 0, 0], R[..., 0, 1], R[..., 1, 0], R[..., 1, 1] = c, s, -s, c
    return np.einsum("eki,ekl,elj->eij", R, Gs, R)


def _laminate_shear(layers, thickness, method):
    """Shear energy per unit resultant in laminate axes, using z/thickness.

    energy: independent unit Mx and My gradients, no in-plane resultants.
    Integrate normal stress through each ply to recover continuous shear.
    Principal bending directions are assumed aligned with section axes.
    parabolic: prescribe a homogeneous shear-stress shape across all plies.
    Three Gauss points integrate the quadratic stress products exactly.
    """
    if method not in ("energy", "parabolic"):
        raise ValueError("laminate_shear must be mean, parabolic or energy")
    if not np.isfinite(thickness) or thickness <= 0 or not layers:
        raise ValueError("positive laminate thickness required")
    abd = np.zeros((6, 6))
    z = -.5
    profiles = []
    for Q, shear, h in layers:
        # symmetry relative to the largest term: a blank MAT8 G1Z / G2Z is 1e3 G12 (~6e12 Pa), and a rotated
        # ply's off-diagonal terms then differ by ~1e-3 from rounding, which an absolute atol of 1e-8 rejected
        ok = np.isfinite(h) and h > 0 and np.isfinite(Q).all() and np.isfinite(shear).all()
        if ok:
            ok = np.allclose(shear, shear.T, rtol=0.0, atol=1e-9 * float(np.abs(shear).max()))
            shear = 0.5 * (shear + shear.T)
        if not ok or np.linalg.eigvalsh(shear).min() <= 0:
            raise ValueError("positive ply thickness and positive definite transverse shear are required")
        end = z + h / thickness
        profiles.append((Q, np.linalg.inv(shear), z, end))
        abd += np.kron([[end-z, (end**2-z**2)/2], [(end**2-z**2)/2, (end**3-z**3)/3]], Q)
        z = end
    if method == "energy":
        try:
            response = np.linalg.solve(abd, np.eye(6)[:,3:5])
        except np.linalg.LinAlgError as exc:
            raise ValueError("singular laminate ABD matrix for shear recovery") from exc
    nodes, weights = np.polynomial.legendre.leggauss(3)
    compliance = np.zeros((2, 2))
    tau = np.zeros(2)
    for Q, ginv, lo, hi in profiles:
        if method == "energy":
            a = np.diag(Q @ response[:3])
            b = np.diag(Q @ response[3:])
        else:
            a, b = np.zeros(2), np.full(2, 12.)
        for xi, weight in zip(nodes, weights):
            x = .5*((hi-lo)*xi+lo+hi)
            stress = tau - (x-lo)*(a + .5*(lo+x)*b)
            compliance += .5*(hi-lo)*weight*np.outer(stress, stress)*ginv
        tau -= (hi-lo)*(a + .5*(lo+hi)*b)
    if np.max(abs(tau)) > 1.e-7 or not np.isfinite(compliance).all() or np.linalg.eigvalsh(compliance).min()<=0:
        raise ValueError("invalid laminate shear recovery or nonzero face traction")
    return thickness * np.linalg.inv(compliance)


def laminate_abd(plies, z0=None, *, laminate_shear="mean"):
    """Classical lamination theory.  ``plies``: bottom (-normal side) to top, ``[(Q (3,3) material frame,
    Gs (2,2), t, rho, theta_deg)]``; ``z0``: bottom surface from the reference plane (default ``-T/2``).
    Returns ``A, B, D`` (3,3) in the laminate frame (``B = 1/2 sum Qbar (z_k+1^2 - z_k^2)`` for
    ``eps(z) = eps0 + z kappa``), transverse shear, mass per area and total thickness.
    mean uses 5/6 times the integrated shear stiffness. The energy and parabolic
    options use complementary shear energy, independent of the offset z0."""
    layers = []
    plies = list(plies)
    T = float(sum(p[2] for p in plies))
    z = -0.5 * T if z0 is None else float(z0)
    A, B, D, S = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((2, 2))
    m = 0.0
    for Q, Gs, t, rho, th in plies:
        a = np.array([np.radians(th)])
        Qb = _rot3(np.asarray(Q, float)[None], a)[0]
        Sb = _rot2(np.asarray(Gs, float)[None], a)[0]
        z1 = z + t
        A += Qb * t
        B += Qb * (z1 ** 2 - z ** 2) / 2
        D += Qb * (z1 ** 3 - z ** 3) / 3
        S += Sb * t
        if laminate_shear != "mean":
            layers.append((Qb, Sb, t))
        m += rho * t
        z = z1
    shear = (5. / 6.)*S if laminate_shear == "mean" else _laminate_shear(layers,T,laminate_shear)
    return A, B, D, shear, m, T


def coupling_quad(xl, Bc):
    """Membrane-bending coupling of quads (ne,8,12): ``int Bm^T Bc Bb dA`` with the bilinear membrane strains
    (DOFs ``u, v`` per node) and the curvatures of the MITC4 rotations (DOFs ``w, phi_x, phi_y``)."""
    ne = xl.shape[0]
    K = np.zeros((ne, 8, 12))
    for xi, eta, w in _gauss(2):
        _, dxi, deta = _shape(xi, eta)
        Ji, det = _inv2(_jac(xl, dxi, deta))
        dN = np.einsum("eab,bi->eai", Ji, np.stack([dxi, deta]))
        Bm = np.zeros((ne, 3, 8))
        Bm[:, 0, 0::2] = dN[:, 0]
        Bm[:, 1, 1::2] = dN[:, 1]
        Bm[:, 2, 0::2] = dN[:, 1]
        Bm[:, 2, 1::2] = dN[:, 0]
        Bb = np.zeros((ne, 3, 12))
        Bb[:, 0, 1::3] = dN[:, 0]
        Bb[:, 1, 2::3] = dN[:, 1]
        Bb[:, 2, 1::3] = dN[:, 1]
        Bb[:, 2, 2::3] = dN[:, 0]
        K += np.einsum("e,eai,eab,ebj->eij", w * det, Bm, Bc, Bb, optimize=True)
    return K


def coupling_quad_qm6(xl, t, Q, Bc):
    """Coupling consistent with the QM6 membrane: the incompatible modes ``alpha`` of
    :func:`flaap.structures.shell.qm6_membrane` (same ``t`` (ne,4), ``Q = A/t``) also carry the coupling
    ``int Bi^T Bc Bb``; condensing them from the full element gives the membrane-bending block
    ``Kc - Kci Kii^-1 Kib`` (ne,8,12) and the bending correction ``-Kib^T Kii^-1 Kib`` (ne,12,12), so that a
    positive semi-definite section ``[[A, B], [B, D]]`` gives a positive semi-definite element."""
    ne = xl.shape[0]
    J0i, det0 = _inv2(_jac(xl, *_shape(0.0, 0.0)[1:]))
    Kc = np.zeros((ne, 8, 12))
    Kci = np.zeros((ne, 8, 4))
    Kii = np.zeros((ne, 4, 4))
    Kib = np.zeros((ne, 4, 12))
    for xi, eta, w in _gauss(2):
        N, dxi, deta = _shape(xi, eta)
        Ji, det = _inv2(_jac(xl, dxi, deta))
        dN = np.einsum("eab,bi->eai", Ji, np.stack([dxi, deta]))
        tg = t @ N
        Bm = np.zeros((ne, 3, 8))
        Bm[:, 0, 0::2] = dN[:, 0]
        Bm[:, 1, 1::2] = dN[:, 1]
        Bm[:, 2, 0::2] = dN[:, 1]
        Bm[:, 2, 1::2] = dN[:, 0]
        dP = np.array([[-2 * xi, 0.0], [0.0, -2 * eta]])
        dPx = np.einsum("eab,bm->eam", J0i, dP) * (det0 / det)[:, None, None]
        Bi = np.zeros((ne, 3, 4))
        Bi[:, 0, 0::2] = dPx[:, 0]
        Bi[:, 1, 1::2] = dPx[:, 1]
        Bi[:, 2, 0::2] = dPx[:, 1]
        Bi[:, 2, 1::2] = dPx[:, 0]
        Bb = np.zeros((ne, 3, 12))
        Bb[:, 0, 1::3] = dN[:, 0]
        Bb[:, 1, 2::3] = dN[:, 1]
        Bb[:, 2, 1::3] = dN[:, 1]
        Bb[:, 2, 2::3] = dN[:, 0]
        f = w * det
        Kc += np.einsum("e,eai,eab,ebj->eij", f, Bm, Bc, Bb, optimize=True)
        Kib += np.einsum("e,eai,eab,ebj->eij", f, Bi, Bc, Bb, optimize=True)
        Kci += np.einsum("e,eai,eab,ebj->eij", f * tg, Bm, Q, Bi, optimize=True)
        Kii += np.einsum("e,eai,eab,ebj->eij", f * tg, Bi, Q, Bi, optimize=True)
    X = np.linalg.solve(Kii, Kib)
    return Kc - np.einsum("eij,ejk->eik", Kci, X), -np.einsum("eji,ejk->eik", Kib, X)


def section_quad_matrices(X, t, A, D, S, Bc=None, mass_area=None, lumped=True, drill=1e-3,
                          rotary=False, tn=None, mass_nodal=None, coupling_qm6=True):
    """Global stiffness and mass (ne,24,24) of flat shell quads from section matrices in the element frame:
    ``A, D, Bc`` (ne,3,3) and transverse shear ``S`` (ne,2,2); ``t`` (ne,) thickness (only for the
    integration of the constant section; ``A/t`` etc. are passed to the element routines).  ``tn`` (ne,4):
    corner thicknesses (A, S scale with t, D with t^3 at the integration points); ``mass_nodal`` (ne,4):
    mass per area at the corners.  ``coupling_qm6``: condense the QM6 incompatible modes with the coupling
    (:func:`coupling_quad_qm6`, default); False: bilinear membrane strains only (:func:`coupling_quad`, the
    formulation before 2026-12, which can make an element with a strongly coupled section indefinite)."""
    X = np.asarray(X, float)
    ne = X.shape[0]
    R, xl = local_frames(X)
    t4 = np.repeat(t[:, None], 4, 1) if tn is None else np.asarray(tn, float)
    Kl = np.zeros((ne, 24, 24))
    bidx = np.array([[6 * a + 2, 6 * a + 4, 6 * a + 3] for a in range(4)]).ravel()
    sg = np.tile([1.0, 1.0, -1.0], 4)
    Kb = mitc4_bending(xl, t4, 12.0 * D / (t ** 3)[:, None, None], S / t[:, None, None])
    Kl[:, bidx[:, None], bidx[None, :]] += Kb * sg[None, :, None] * sg[None, None, :]
    Qm = A / t[:, None, None]
    Km = qm6_membrane(xl, t4, Qm, Qm[:, 2, 2], drill)
    midx = np.array([[6 * a, 6 * a + 1, 6 * a + 5] for a in range(4)]).ravel()
    Kl[:, midx[:, None], midx[None, :]] += Km
    if Bc is not None:
        if coupling_qm6:
            Kc, Kbb = coupling_quad_qm6(xl, t4, Qm, Bc)
            Kl[:, bidx[:, None], bidx[None, :]] += Kbb * sg[None, :, None] * sg[None, None, :]
        else:
            Kc = coupling_quad(xl, Bc)
        Kc = Kc * sg[None, None, :]
        uv = np.array([[6 * a, 6 * a + 1] for a in range(4)]).ravel()
        Kl[:, uv[:, None], bidx[None, :]] += Kc
        Kl[:, bidx[:, None], uv[None, :]] += np.swapaxes(Kc, 1, 2)
    if mass_nodal is None:
        Ml = _quad_mass(xl, np.ones((ne, 4)), mass_area, lumped)
    else:
        Ml = _quad_mass(xl, np.asarray(mass_nodal, float), 1.0, lumped)
    if not rotary:
        for c in (3, 4, 5):
            Ml[:, c::6, :] = 0.0
            Ml[:, :, c::6] = 0.0
    return apply_warp_links(_rotate(Kl, R), X, R), _rotate(Ml, R), R


def dst_bending(xl, D, S):
    """Shear-flexible triangle bending (ne,9,9): the DKT of :func:`flaap.structures.shell.dkt_bending` with
    the Kirchhoff constraint on each edge relaxed to a constant tangential shear strain (Batoz-Lardeur DST).
    DOFs ``w, rx, ry`` per node, ``g = (-ry, rx)`` is the rotation field (quadratic, nodal values + edge
    midpoints), ``D`` (ne,3,3) the bending section matrix [Mxx, Myy, Mxy] = D [kxx, kyy, 2 kxy] and ``S``
    (ne,2,2) the transverse shear stiffness, both in the element frame.

    Edge k = (i, j) of length ``l``: the midpoint tangential rotation follows from the Timoshenko beam relation
    ``gamma = -(D_s / S_s) g_s''`` with ``D_s = 1 / (v^T D^-1 v)``, ``v = (c^2, s^2, cs)`` and ``S_s = s^T S s``:
    ``g_sm = 3/(2(1+phi)) dw/l - (1 - 2 phi) / (4 (1+phi)) (g_si + g_sj)``, ``phi = 12 D_s / (S_s l^2)``.
    Bending energy of the curvature field of ``g``; shear energy of ``gamma = sum_k gamma_k l_k N_k`` with the
    lowest-order edge (Nedelec) field ``N_ij = L_i grad L_j - L_j grad L_i`` (tangential component 1 / l on its
    own edge, 0 on the others), ``gamma_k = dw/l - (g_si + g_sj + 4 g_sm) / 6``.  ``phi -> 0`` (thin, or no
    shear stiffness) is exactly the DKT.  The membrane-bending coupling (:func:`coupling_tri`) stays DKT."""
    from ..structures.shell import _EDGES, _TRI3_GP, _lst_dN
    ne = xl.shape[0]
    C = np.zeros((ne, 6, 2, 9))
    for i in range(3):
        C[:, i, 0, 3 * i + 2] = -1.0
        C[:, i, 1, 3 * i + 1] = 1.0
    Cs = np.zeros((ne, 3, 9))
    Lk_all = np.zeros((ne, 3))
    s_max = np.abs(S).max(axis=(1, 2))
    try:
        Dinv = np.linalg.inv(D)
        ok = np.all(np.isfinite(Dinv), axis=(1, 2)) & (s_max > 0.0)
    except np.linalg.LinAlgError:
        Dinv, ok = np.zeros_like(D), np.zeros(ne, bool)
    for k, (i, j) in enumerate(_EDGES):
        d = xl[:, j] - xl[:, i]
        Lk = np.linalg.norm(d, axis=1)
        Lk_all[:, k] = Lk
        sv = d / Lk[:, None]
        n = np.stack([sv[:, 1], -sv[:, 0]], 1)
        v = np.stack([sv[:, 0] ** 2, sv[:, 1] ** 2, sv[:, 0] * sv[:, 1]], 1)
        Ds = 1.0 / np.maximum(np.einsum("ea,eab,eb->e", v, Dinv, v), 1e-300)
        Ss = np.einsum("ea,eab,eb->e", sv, S, sv)
        phi = np.where(ok & (Ss > 0.0), 12.0 * Ds / (np.maximum(Ss, 1e-300) * Lk ** 2), 0.0)
        gi, gj = C[:, i], C[:, j]
        gs_i = np.einsum("ea,eaq->eq", sv, gi)
        gs_j = np.einsum("ea,eaq->eq", sv, gj)
        gn = 0.5 * (np.einsum("ea,eaq->eq", n, gi) + np.einsum("ea,eaq->eq", n, gj))
        al = 1.5 / (1.0 + phi)
        be = -(1.0 - 2.0 * phi) / (4.0 * (1.0 + phi))
        gs = be[:, None] * (gs_i + gs_j)
        gs[:, 3 * j] += al / Lk
        gs[:, 3 * i] -= al / Lk
        C[:, 3 + k] = sv[:, :, None] * gs[:, None, :] + n[:, :, None] * gn[:, None, :]
        gam = -(gs_i + gs_j + 4.0 * gs) / 6.0
        gam[:, 3 * j] += 1.0 / Lk
        gam[:, 3 * i] -= 1.0 / Lk
        Cs[:, k] = gam
    K = np.zeros((ne, 9, 9))
    x, y = xl[:, :, 0], xl[:, :, 1]
    A2 = (x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0])
    bb = np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], 1) / A2[:, None]
    cc = np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], 1) / A2[:, None]
    grad = np.stack([bb, cc], 2)                                   # (ne,3,2) d lambda_i / d(x, y)
    for L, w in zip(*_TRI3_GP):
        dN, A = _lst_dN(L, xl)
        gx, gy = C[:, :, 0, :], C[:, :, 1, :]
        B = np.stack([np.einsum("en,enq->eq", dN[:, 0], gx), np.einsum("en,enq->eq", dN[:, 1], gy),
                      np.einsum("en,enq->eq", dN[:, 1], gx) + np.einsum("en,enq->eq", dN[:, 0], gy)], 1)
        K += np.einsum("e,eai,eab,ebj->eij", w * A, B, D, B, optimize=True)
        Nm = np.zeros((ne, 2, 3))
        for k, (i, j) in enumerate(_EDGES):
            Nm[:, :, k] = Lk_all[:, k, None] * (L[i] * grad[:, j] - L[j] * grad[:, i])
        Bs = np.einsum("eak,ekq->eaq", Nm, Cs)
        K += np.einsum("e,eai,eab,ebj->eij", w * A, Bs, S, Bs, optimize=True)
    return K


def section_tri_matrices(X, t, A, D, mass_area, lumped=True, drill=1e-3, rotary=False, Bc=None, S=None):
    """Global stiffness and mass (ne,18,18) of DKT + Allman triangles from section matrices in the element
    frame; ``Bc`` (ne,3,3): membrane-bending coupling (:func:`coupling_tri`); ``S`` (ne,2,2): transverse shear
    stiffness -> shear-flexible bending (:func:`dst_bending`), ``None`` = pure DKT."""
    X = np.asarray(X, float)
    ne = X.shape[0]
    R, xl = local_frames(X)
    Kl = np.zeros((ne, 18, 18))
    bidx = np.array([[6 * a + 2, 6 * a + 3, 6 * a + 4] for a in range(3)]).ravel()
    if S is None:
        Kl[:, bidx[:, None], bidx[None, :]] += dkt_bending(xl, t, 12.0 * D / (t ** 3)[:, None, None])
    else:
        Kl[:, bidx[:, None], bidx[None, :]] += dst_bending(xl, D, S)
    Qm = A / t[:, None, None]
    midx = np.array([[6 * a, 6 * a + 1, 6 * a + 5] for a in range(3)]).ravel()
    Kl[:, midx[:, None], midx[None, :]] += allman_membrane(xl, t, Qm, Qm[:, 2, 2], drill)
    if Bc is not None:
        Kc = coupling_tri(xl, Bc)
        Kl[:, midx[:, None], bidx[None, :]] += Kc
        Kl[:, bidx[:, None], midx[None, :]] += np.swapaxes(Kc, 1, 2)
    Ml = _tri_mass(xl, np.ones(ne), mass_area, lumped)
    if not rotary:
        for c in (3, 4, 5):
            Ml[:, c::6, :] = 0.0
            Ml[:, :, c::6] = 0.0
    return _rotate(Kl, R), _rotate(Ml, R), R


# ------------------------------------------------------------------ 1-D elements
def _skew(d):
    return np.array([[0, -d[2], d[1]], [d[2], 0, -d[0]], [-d[1], d[0], 0]])


def _blk(L, n=2):
    B = np.zeros((3 * n, 3 * n))
    for k in range(n):
        B[3 * k:3 * k + 3, 3 * k:3 * k + 3] = L
    return B


def _link(w):
    """u_end = S u_grid for an end point at offset ``w`` from the grid (rigid link, basic)."""
    S = np.eye(6)
    S[:3, 3:] = -_skew(w)
    return S


def _bend_k(EI, L, phi):
    c = EI / ((1 + phi) * L ** 3)
    return c * np.array([[12, 6 * L, -12, 6 * L], [6 * L, (4 + phi) * L * L, -6 * L, (2 - phi) * L * L],
                         [-12, -6 * L, 12, -6 * L], [6 * L, (2 - phi) * L * L, -6 * L, (4 + phi) * L * L]])


def _bend_m(mL, L):
    return mL / 420.0 * np.array([[156, 22 * L, 54, -13 * L], [22 * L, 4 * L * L, 13 * L, -3 * L * L],
                                  [54, 13 * L, 156, -22 * L], [-13 * L, -3 * L * L, -22 * L, 4 * L * L]])


def beam_matrices(xa, xb, v, E, G, A, I1, I2, J, k1=None, k2=None, m_len=0.0, rho_ip=0.0, lumped=True,
                  lumped_torsion=False):
    """Stiffness and mass (12,12) in basic of a straight 3-D beam between the points ``xa, xb``; element y in
    the plane of the axis and ``v`` (plane 1: ``v, theta_z``, I1, K1; plane 2: ``w, theta_y``, I2, K2).
    Timoshenko shear ``phi = 12 E I / (K A G L^2)`` (``K`` None or 0: rigid in shear).  ``m_len``: mass per
    length; ``rho_ip``: torsional mass moment per length (``rho (I1 + I2)``): consistent mass ``rho_ip L
    [[2, 1], [1, 2]] / 6`` on the axial rotations and lumped mass ``rho_ip L / 2`` on the axial rotation of each
    end, both only with ``lumped_torsion`` (CBEAM, as Nastran).  A CBAR has no torsional inertia, lumped or
    consistent (MSC CBAR mass; pt145 against its f06: consistent CBAR torsion modes 2 / 5 / 6 were 0.026 / 0.025 /
    0.024 % low with the term, and (f_N/f_F)^2 - 1 = 0.052 % is its share of the torsional inertia)."""
    xa, xb, v = (np.asarray(p, float) for p in (xa, xb, v))
    ax = xb - xa
    L = float(np.linalg.norm(ax))
    if L <= 0:
        raise NastranCardError("beam of zero length")
    ex = ax / L
    vy = v - (v @ ex) * ex
    if np.linalg.norm(vy) < 1e-8 * max(np.linalg.norm(v), 1e-300):
        raise NastranCardError("orientation vector parallel to the beam axis")
    ey = vy / np.linalg.norm(vy)
    Lam = np.array([ex, ey, np.cross(ex, ey)])
    K = np.zeros((12, 12))
    M = np.zeros((12, 12))
    bar = np.array([[1.0, -1.0], [-1.0, 1.0]])
    for (i, j), kk in (((0, 6), E * A / L), ((3, 9), G * J / L)):
        K[np.ix_([i, j], [i, j])] += kk * bar
    D2 = np.diag([1.0, -1.0, 1.0, -1.0])
    for idx, EI, kf, sgn in (((1, 5, 7, 11), E * I1, k1, None), ((2, 4, 8, 10), E * I2, k2, D2)):
        phi = 12 * EI / (kf * A * G * L * L) if (kf and A > 0 and G > 0) else 0.0
        Kp = _bend_k(EI, L, phi)
        K[np.ix_(idx, idx)] += Kp if sgn is None else sgn @ Kp @ sgn
        if not lumped and m_len:
            Mp = _bend_m(m_len * L, L)
            M[np.ix_(idx, idx)] += Mp if sgn is None else sgn @ Mp @ sgn
    if lumped:
        for c in range(3):
            M[c, c] += 0.5 * m_len * L
            M[6 + c, 6 + c] += 0.5 * m_len * L
        if lumped_torsion:
            M[3, 3] += 0.5 * rho_ip * L
            M[9, 9] += 0.5 * rho_ip * L
    else:
        cm = np.array([[2.0, 1.0], [1.0, 2.0]]) / 6.0
        M[np.ix_([0, 6], [0, 6])] += m_len * L * cm
        if lumped_torsion:
            M[np.ix_([3, 9], [3, 9])] += rho_ip * L * cm
    T = _blk(Lam, 4)
    return T.T @ K @ T, T.T @ M @ T


def _beam_frame(xa, xb, v):
    """Rows ``[x, y, z]`` of the element frame (x along A->B, y in the plane of x and ``v``)."""
    ax = np.asarray(xb, float) - np.asarray(xa, float)
    ex = ax / np.linalg.norm(ax)
    v = np.asarray(v, float)
    vy = v - (v @ ex) * ex
    if np.linalg.norm(vy) < 1e-8 * max(np.linalg.norm(v), 1e-300):
        raise NastranCardError("orientation vector parallel to the beam axis")
    ey = vy / np.linalg.norm(vy)
    return np.array([ex, ey, np.cross(ex, ey)])


def _beam_piece(xa, xb, v, E, G, q, k1, k2, rho, lumped, where, lumped_torsion=False):
    """Constant-section beam ``(K, M, mass per length)``; ``q``: A, I1, I2, I12, J, nsm.  ``I12 != 0``: the
    section is rotated to its principal axes (``[[I1, I12], [I12, I2]] = int [y z]^T [y z] dA`` in the element
    (y, z), i.e. ``I12 = int y z dA`` - the sign convention is a FLAAP assumption, not checked against Nastran);
    K1 / K2 are then ignored (rigid transverse shear), as the OptiStruct PBAR reference states for I12 != 0
    (https://help.altair.com/hwsolvers/os/topics/solvers/os/pbar_bulk_r.htm)."""
    I1, I2, I12 = q["I1"], q["I2"], q["I12"]
    vv = v
    if I12:
        k1 = k2 = None
        if I1 <= 0 or I2 <= 0 or I1 * I2 <= I12 ** 2:
            raise NastranCardError(f"{where}: I1 I2 > I12^2 (and I1, I2 > 0) is required (I1 {I1:.6g}, I2 {I2:.6g}, "
                                   f"I12 {I12:.6g})")
        Lam = _beam_frame(xa, xb, v)
        lam_, vec = np.linalg.eigh(np.array([[I1, I12], [I12, I2]]))
        k = int(np.argmax(np.abs(vec[0])))
        c = vec[:, k] * np.sign(vec[0, k])
        vv = c[0] * Lam[1] + c[1] * Lam[2]
        I1, I2 = float(lam_[k]), float(lam_[1 - k])
    mlen = rho * q["A"] + q["nsm"]
    K, M = beam_matrices(xa, xb, vv, E, G, q["A"], I1, I2, q["J"], k1, k2, mlen, rho * (I1 + I2), lumped,
                         lumped_torsion)
    neutral = q.get("neutral", (0.,0.))
    mass_offset = q.get("nsm_ctr", (0.,0.))
    nsi = q.get("NSI", 0.)
    if any((*neutral, *mass_offset, nsi)):
        # CBEAM end points are on the shear axis. Only axial extension uses
        # the centroidal line. Bending/shear and twist retain the original axis.
        frame = _beam_frame(xa, xb, v)
        def link(offset):
            return np.kron(np.eye(2), _link(np.asarray(offset) @ frame[1:]))
        T = link(neutral)
        axial = np.r_[-frame[0], np.zeros(3), frame[0], np.zeros(3)]
        Ka = E*q["A"]/np.linalg.norm(np.subtract(xb,xa)) * np.outer(axial, axial)
        K += T.T @ Ka @ T - Ka
        def inertia(m, ip):
            return beam_matrices(xa, xb, vv, E, G, q["A"], I1, I2, q["J"], k1, k2,
                                 m, ip, lumped, lumped_torsion)[1]
        U = link(mass_offset)
        M = T.T @ inertia(rho*q["A"],rho*(I1+I2)) @ T + U.T @ inertia(q["nsm"],nsi) @ U
    return K, M, mlen


def bar_element(xa, xb, v, E, G, p, rho, lumped=True, where="beam", nsub=8, lumped_torsion=False):
    """Stiffness, mass (12,12, basic, at the element ends ``xa, xb``) and total mass of a CBAR / CBEAM with the
    property dict ``p``.  A tapered PBEAM / PBEAML (``p["prop_at"](x/xb)``) is ``nsub`` constant-section pieces
    with the properties at their midpoints (PBEAM: A, I1, I2, I12, J, NSM linear between stations; PBEAML:
    dimensions linear), the inner nodes statically condensed (consistent mass: Guyan with the same
    transformation; lumped: piece masses to the ends by linear weights).  The interpolation is a FLAAP choice
    (Nastran's own tapered-beam integration is not reproduced).  ``lumped_torsion`` (CBEAM): the lumped mass also
    carries the torsional inertia ``rho (I1 + I2)`` per length on the axial rotations (see
    :func:`beam_matrices`; tapered: piece values to the ends by the same linear weights)."""
    k1, k2 = p.get("K1"), p.get("K2")
    if "prop_at" not in p:
        K, M, mlen = _beam_piece(xa, xb, v, E, G, p, k1, k2, rho, lumped, where, lumped_torsion)
        return K, M, mlen * float(np.linalg.norm(np.asarray(xb) - np.asarray(xa)))
    xa, xb = np.asarray(xa, float), np.asarray(xb, float)
    n = nsub + 1
    s = np.linspace(0.0, 1.0, n)
    pts = xa[None] + s[:, None] * (xb - xa)[None]
    Kc, Mc, node_m, node_ip = np.zeros((6 * n, 6 * n)), np.zeros((6 * n, 6 * n)), np.zeros(n), np.zeros(n)
    h = float(np.linalg.norm(xb - xa)) / nsub
    for j in range(nsub):
        q = p["prop_at"]((j + 0.5) / nsub)
        Kj, Mj, mlen = _beam_piece(pts[j], pts[j + 1], v, E, G, q, q.get("K1", k1), q.get("K2", k2), rho, lumped,
                                   where, lumped_torsion)
        ix = np.arange(6 * j, 6 * j + 12)
        Kc[np.ix_(ix, ix)] += Kj
        Mc[np.ix_(ix, ix)] += Mj
        node_m[j] += 0.5 * mlen * h
        node_m[j + 1] += 0.5 * mlen * h
        node_ip[j] += 0.5 * rho * (q["I1"] + q["I2"]) * h
        node_ip[j + 1] += 0.5 * rho * (q["I1"] + q["I2"]) * h
    e = np.r_[0:6, 6 * (n - 1):6 * n]
    i = np.arange(6, 6 * (n - 1))
    try:
        X = np.linalg.solve(Kc[np.ix_(i, i)], Kc[np.ix_(i, e)])
    except np.linalg.LinAlgError:
        raise NastranCardError(f"{where}: tapered beam with a zero stiffness (A, I1, I2 or J = 0)") from None
    K = Kc[np.ix_(e, e)] - Kc[np.ix_(e, i)] @ X
    if lumped:
        M = np.zeros((12, 12))
        ma, mb = float(node_m @ (1 - s)), float(node_m @ s)
        M[[0, 1, 2], [0, 1, 2]] = ma
        M[[6, 7, 8], [6, 7, 8]] = mb
        if lumped_torsion:
            ex = (xb - xa) / float(np.linalg.norm(xb - xa))
            M[3:6, 3:6] += float(node_ip @ (1 - s)) * np.outer(ex, ex)
            M[9:12, 9:12] += float(node_ip @ s) * np.outer(ex, ex)
    else:
        Tg = np.zeros((6 * n, 12))
        Tg[e, np.arange(12)] = 1.0
        Tg[i] = -X
        M = Tg.T @ Mc @ Tg
    return 0.5 * (K + K.T), 0.5 * (M + M.T), float(node_m.sum())


def pin_release(K, Lam, pa, pb, where="beam"):
    """Static condensation of the pin-flag components ``pa`` / ``pb`` (strings of 1-6, element frame ``Lam``
    rows) of a beam stiffness (12,12, basic): the released end forces are zero."""
    rel = _comps(pa or "") + [6 + c for c in _comps(pb or "")]
    if not rel:
        return K
    T = _blk(Lam, 4)
    Kl = T @ K @ T.T
    keep = [c for c in range(12) if c not in rel]
    Krr = Kl[np.ix_(rel, rel)]
    sc = float(np.abs(Krr).max()) or 1.0
    if np.linalg.matrix_rank(Krr, tol=1e-9 * sc) < len(rel):
        raise NastranCardError(f"{where}: pin flags PA {pa or '-'} / PB {pb or '-'} release a rigid-body motion of "
                               "the element (e.g. the same component at both ends)")
    Kn = np.zeros((12, 12))
    Kn[np.ix_(keep, keep)] = Kl[np.ix_(keep, keep)] - Kl[np.ix_(keep, rel)] @ np.linalg.solve(
        Krr, Kl[np.ix_(rel, keep)])
    Kn = T.T @ Kn @ T
    return 0.5 * (Kn + Kn.T)


# ------------------------------------------------------------------ CSHEAR
def shear_panel_matrices(X, t, Gm, mass_area, lumped=True):
    """Shear panel (ne,24,24) in basic: membrane shear energy ``G t A gamma0^2`` with the shear strain of the
    bilinear in-plane displacements at the centre (constant shear flow; no normal stresses).  Nastran's
    CSHEAR theory for tapered / warped panels and the F1 / F2 edge stiffening are not reproduced."""
    X = np.asarray(X, float)
    ne = X.shape[0]
    R, xl = local_frames(X)
    Kl = np.zeros((ne, 24, 24))
    _, dxi, deta = _shape(0.0, 0.0)
    Ji, det = _inv2(_jac(xl, dxi, deta))
    dN = np.einsum("eab,bi->eai", Ji, np.stack([dxi, deta]))
    Bs = np.zeros((ne, 24))
    Bs[:, 0::6] = dN[:, 1]
    Bs[:, 1::6] = dN[:, 0]
    area = 4.0 * det
    Kl += (Gm * t * area)[:, None, None] * np.einsum("ei,ej->eij", Bs, Bs)
    Ml = np.zeros((ne, 24, 24))
    mn = np.asarray(mass_area, float) * area / 4.0
    for a in range(4):
        for c in range(3):
            Ml[:, 6 * a + c, 6 * a + c] = mn
    return _rotate(Kl, R), _rotate(Ml, R), area


# ------------------------------------------------------------------ solids
# natural coordinates of the corners; mid-edge nodes are matched to the edge midpoints geometrically
_NAT = {
    "hex": np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
                     [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], float),
    "penta": np.array([[0, 0, -1], [1, 0, -1], [0, 1, -1], [0, 0, 1], [1, 0, 1], [0, 1, 1]], float),
    "tet": np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float),
}
_EDGES3 = {
    "hex": ((0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 5), (2, 6), (3, 7), (4, 5), (5, 6), (6, 7), (7, 4)),
    "penta": ((0, 1), (1, 2), (2, 0), (0, 3), (1, 4), (2, 5), (3, 4), (4, 5), (5, 3)),
    "tet": ((0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)),      # = flaap.structures.solid.TET10_EDGES
}
_FLIP = {"hex": [0, 3, 2, 1, 4, 7, 6, 5], "penta": [0, 2, 1, 3, 5, 4], "tet": [0, 2, 1, 3]}
_MONO = {           # polynomial spaces: exponents of (r, s, t)
    "hex20": [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (0, 1, 1), (1, 0, 1), (2, 0, 0), (0, 2, 0),
              (0, 0, 2), (1, 1, 1), (2, 1, 0), (2, 0, 1), (1, 2, 0), (0, 2, 1), (1, 0, 2), (0, 1, 2), (2, 1, 1),
              (1, 2, 1), (1, 1, 2)],
    "penta6": [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1)],
    "penta15": [(0, 0, 0), (1, 0, 0), (0, 1, 0), (2, 0, 0), (1, 1, 0), (0, 2, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1),
                (2, 0, 1), (1, 1, 1), (0, 2, 1), (0, 0, 2), (1, 0, 2), (0, 1, 2)],
}


def _tri_rule(deg):
    if deg <= 2:
        a = 1.0 / 6.0
        return np.array([[a, a], [1 - 2 * a, a], [a, 1 - 2 * a]]), np.full(3, 1.0 / 6.0)
    a, b = 0.445948490915965, 0.091576213509771                  # Dunavant degree 4 (checked in the tests)
    wa, wb = 0.223381589678011 / 2, 0.109951743655322 / 2
    p = [[a, a], [1 - 2 * a, a], [a, 1 - 2 * a], [b, b], [1 - 2 * b, b], [b, 1 - 2 * b]]
    return np.array(p), np.array([wa] * 3 + [wb] * 3)


def _solid_rule(kind):
    if kind == "hex20":
        g, w = np.polynomial.legendre.leggauss(3)
        return (np.array([[a, b, c] for a in g for b in g for c in g]),
                np.array([wa * wb * wc for wa in w for wb in w for wc in w]))
    tp, tw = _tri_rule(2 if kind == "penta6" else 4)
    g, w = np.polynomial.legendre.leggauss(2 if kind == "penta6" else 3)
    return (np.array([[p[0], p[1], c] for p in tp for c in g]), np.array([a * b for a in tw for b in w]))


def _mono(P, exps):
    """Monomials (np, nm) and their derivatives (np, 3, nm) at the points ``P`` (np, 3)."""
    P = np.atleast_2d(P)
    ex = np.array(exps)
    V = np.prod(P[:, None, :] ** ex[None], axis=2)
    dV = np.zeros((P.shape[0], 3, len(exps)))
    for a in range(3):
        e2 = ex.copy()
        e2[:, a] = np.maximum(e2[:, a] - 1, 0)
        dV[:, a] = ex[None, :, a] * np.prod(P[:, None, :] ** e2[None], axis=2)
    return V, dV


def solid_nat_nodes(kind):
    """Natural coordinates of the nodes of ``hex20`` / ``penta6`` / ``penta15`` (corners, then the mid-edges in
    :data:`_EDGES3` order)."""
    base = "hex" if kind.startswith("hex") else "penta"
    c = _NAT[base]
    if kind in ("hex8", "penta6"):
        return c
    return np.vstack([c, [0.5 * (c[i] + c[j]) for i, j in _EDGES3[base]]])


def iso_solid_matrices(kind, X, D, rho, lumped=False):
    """Isoparametric ``hex20`` / ``penta6`` / ``penta15`` (shape functions from the polynomial space
    :data:`_MONO` through the nodes; full Gauss rules: 3x3x3, triangle 3 x 2, triangle 6 x 3): ``K, M``
    (ne, 3nn, 3nn), DOFs ux uy uz per node.  Lumped mass: row sums for penta6, HRZ diagonal scaling for the
    quadratic elements (FLAAP choice)."""
    from ..structures.solid import _B, _expand_mass
    X = np.asarray(X, float)
    ne, nn = X.shape[:2]
    Vi = np.linalg.inv(_mono(solid_nat_nodes(kind), _MONO[kind])[0])
    K = np.zeros((ne, 3 * nn, 3 * nn))
    Ms = np.zeros((ne, nn, nn))
    for p, w in zip(*_solid_rule(kind)):
        V, dV = _mono(p[None], _MONO[kind])
        N, dNr = V[0] @ Vi, dV[0] @ Vi
        J = np.einsum("ai,eik->eak", dNr, X)
        det = np.linalg.det(J)
        if np.any(det <= 0):
            raise NastranCardError(f"{kind}: non-positive Jacobian (distorted element or wrong node order)")
        dN = np.linalg.solve(J, np.broadcast_to(dNr, (ne, 3, nn)))
        B = _B(dN)
        K += np.einsum("e,eai,ab,ebj->eij", w * det, B, D, B, optimize=True)
        Ms += (rho * w * det)[:, None, None] * np.outer(N, N)[None]
    if lumped:
        if kind == "penta6":
            dg = Ms.sum(axis=2)
        else:
            tot = Ms.sum(axis=(1, 2))
            dg = np.einsum("eii->ei", Ms)
            dg = dg * (tot / dg.sum(axis=1))[:, None]
        Ms = np.zeros_like(Ms)
        Ms[:, np.arange(nn), np.arange(nn)] = dg
    return K, _expand_mass(Ms)


def order_solid(card, conn, X, where):
    """``(kind, ordered node indices)`` of a CHEXA / CPENTA / CTETRA: corner order flipped for a negative
    volume, mid-edge nodes matched to the edge midpoints (any input order).  ``conn``: node indices with -1 for
    blank grids; ``X`` the coordinates of all nodes."""
    base = {"CHEXA": "hex", "CPENTA": "penta", "CTETRA": "tet"}[card]
    nc = len(_NAT[base])
    corners, mids = list(conn[:nc]), [g for g in conn[nc:]]
    if min(corners) < 0:
        raise NastranCardError(f"{where}: a corner grid is blank")
    nm = sum(g >= 0 for g in mids)
    if nm not in (0, len(_EDGES3[base])):
        raise NastranCardError(f"{where}: {nm} of {len(_EDGES3[base])} mid-side grids given (elements with some "
                               "mid-side nodes deleted are not supported)")
    Xc = X[corners]
    if base == "tet":
        vol = np.cross(Xc[1] - Xc[0], Xc[2] - Xc[0]) @ (Xc[3] - Xc[0])
    else:
        dNr = _mono(np.mean(_NAT[base], axis=0)[None], _MONO["hex20" if base == "hex" else "penta6"])[1][0]
        if base == "hex":                     # trilinear derivatives at the centre from the 8-node space
            ex8 = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (0, 1, 1), (1, 0, 1), (1, 1, 1)]
            V8 = _mono(_NAT["hex"], ex8)[0]
            dNr = _mono(np.zeros((1, 3)), ex8)[1][0] @ np.linalg.inv(V8)
        else:
            dNr = dNr @ np.linalg.inv(_mono(_NAT["penta"], _MONO["penta6"])[0])
        vol = np.linalg.det(dNr @ Xc)
    if abs(vol) <= 1e-14 * max(np.ptp(Xc, axis=0).max(), 1e-300) ** 3:
        raise NastranCardError(f"{where}: degenerate element (zero volume)")
    if vol < 0:
        corners = [corners[k] for k in _FLIP[base]]
    if not nm:
        return {"hex": "hex8", "penta": "penta6", "tet": "tet4"}[base], corners
    Xc = X[corners]
    Xm = X[mids]
    out = []
    for i, j in _EDGES3[base]:
        m = 0.5 * (Xc[i] + Xc[j])
        dist = np.linalg.norm(Xm - m, axis=1)
        k = int(np.argmin(dist))
        if dist[k] > 0.25 * np.linalg.norm(Xc[j] - Xc[i]):
            raise NastranCardError(f"{where}: no mid-side grid near the midpoint of edge {i + 1}-{j + 1}")
        out.append(mids[k])
    if len(set(out)) != len(out):
        raise NastranCardError(f"{where}: mid-side grids cannot be matched to the edges")
    return {"hex": "hex20", "penta": "penta15", "tet": "tet10"}[base], corners + out


def solid_matrices(kind, X, E, nu, rho, lumped=False):
    """``K, M`` (ne, 3nn, 3nn) of one solid type: hex8 (incompatible modes), tet4, tet10 from
    :mod:`flaap.structures.solid`; hex20, penta6, penta15 from :func:`iso_solid_matrices`."""
    from ..structures import solid as so
    if kind == "hex8":
        return so.hex8_matrices(X, E, nu, rho, lumped)
    if kind == "tet4":
        return so.tet4_matrices(X, E, nu, rho, lumped)
    if kind == "tet10":
        return so.tet10_matrices(X, E, nu, rho, lumped)
    return iso_solid_matrices(kind, X, so.iso_D(E, nu), rho, lumped)


# ------------------------------------------------------------------ triangle membrane-bending coupling
def coupling_tri(xl, Bc):
    """Membrane-bending coupling of the DKT + Allman triangle (ne,9,9): ``int Bm^T Bc kappa dA`` with the
    Allman membrane strains (DOFs ``u, v, theta_z`` per node) and the DKT curvatures in FLAAP's sign
    (``kappa = -(w,xx, w,yy, 2 w,xy)``, DOFs ``w, rx, ry``), on the same 3-point rule as both element parts,
    so a positive semi-definite section ``[[A, B], [B, D]]`` gives a positive semi-definite element."""
    from ..structures.shell import _EDGES, _TRI3_GP, _lst_dN
    ne = xl.shape[0]
    C = np.zeros((ne, 6, 2, 9))                     # as flaap.structures.shell.dkt_bending
    for i in range(3):
        C[:, i, 0, 3 * i + 2] = -1.0
        C[:, i, 1, 3 * i + 1] = 1.0
    for k, (i, j) in enumerate(_EDGES):
        d = xl[:, j] - xl[:, i]
        Lk = np.linalg.norm(d, axis=1)
        s = d / Lk[:, None]
        n = np.stack([s[:, 1], -s[:, 0]], 1)
        gi, gj = C[:, i], C[:, j]
        gs_i = np.einsum("ea,eaq->eq", s, gi)
        gs_j = np.einsum("ea,eaq->eq", s, gj)
        gn = 0.5 * (np.einsum("ea,eaq->eq", n, gi) + np.einsum("ea,eaq->eq", n, gj))
        gs = -0.25 * (gs_i + gs_j)
        gs[:, 3 * j] += 1.5 / Lk
        gs[:, 3 * i] -= 1.5 / Lk
        C[:, 3 + k] = s[:, :, None] * gs[:, None, :] + n[:, :, None] * gn[:, None, :]
    T = np.zeros((ne, 12, 9))                      # as flaap.structures.shell.allman_membrane
    for i in range(3):
        T[:, 2 * i, 3 * i] = 1.0
        T[:, 2 * i + 1, 3 * i + 1] = 1.0
    for k, (i, j) in enumerate(_EDGES):
        m = 3 + k
        dx = xl[:, j, 0] - xl[:, i, 0]
        dy = xl[:, j, 1] - xl[:, i, 1]
        for a in (i, j):
            T[:, 2 * m, 3 * a] = 0.5
            T[:, 2 * m + 1, 3 * a + 1] = 0.5
        T[:, 2 * m, 3 * j + 2] += dy / 8.0
        T[:, 2 * m, 3 * i + 2] -= dy / 8.0
        T[:, 2 * m + 1, 3 * j + 2] -= dx / 8.0
        T[:, 2 * m + 1, 3 * i + 2] += dx / 8.0
    K = np.zeros((ne, 9, 9))
    for L, w in zip(*_TRI3_GP):
        dN, A = _lst_dN(L, xl)
        gx, gy = C[:, :, 0, :], C[:, :, 1, :]
        Bb = -np.stack([np.einsum("en,enq->eq", dN[:, 0], gx), np.einsum("en,enq->eq", dN[:, 1], gy),
                        np.einsum("en,enq->eq", dN[:, 1], gx) + np.einsum("en,enq->eq", dN[:, 0], gy)], 1)
        Bm = np.zeros((ne, 3, 12))
        Bm[:, 0, 0::2] = dN[:, 0]
        Bm[:, 1, 1::2] = dN[:, 1]
        Bm[:, 2, 0::2] = dN[:, 1]
        Bm[:, 2, 1::2] = dN[:, 0]
        Bt = np.einsum("eai,eij->eaj", Bm, T)
        K += np.einsum("e,eai,eab,ebj->eij", w * A, Bt, Bc, Bb, optimize=True)
    return K


# ------------------------------------------------------------------ FE model
@dataclass
class NastranFE:
    """Assembled model: full ``K, M`` (6 per grid, basic frame), constraint transformation ``T`` (full basic
    DOFs <- independent DOFs, in the grids' CD components), the SPC'd independent DOFs and the reduced free
    set used by :meth:`modes` and :meth:`static`."""
    deck: NastranDeck
    node_ids: np.ndarray
    nodes: np.ndarray
    K: sp.csr_matrix
    M: sp.csr_matrix
    T: sp.csr_matrix
    spc_dofs: np.ndarray        # constrained DOFs (global = CD components, 6 per grid)
    free: np.ndarray            # columns of T that are free (not SPC'd, with stiffness)
    info: dict = field(default_factory=dict)
    _lu: object = None
    recovery: dict = field(default_factory=dict)  # selected element stiffness matrices for MONPNT3
    ind_dofs: np.ndarray = None  # global DOFs that are the columns of T
    element_matrices: dict = field(default_factory=dict)  # opt-in DOFs, K, WTMASS*M for force balance
    stress_data: list = field(default_factory=list)       # opt-in element groups of flaap.stress (deck units)
    B: sp.csr_matrix | None = None   # viscous damping of CDAMP1/2, CVISC, PBUSH B (full basic DOFs); None: none
    aset: np.ndarray | None = None   # positions in ``free`` of the analysis set (Guyan reduction of the modes)
    _guyan: object = None

    @property
    def ndof(self) -> int:
        return 6 * len(self.node_ids)

    def modal_damping(self, shapes) -> np.ndarray | None:
        """``B_hh = Phi^T B Phi`` of the dampers for mode shapes ``shapes`` (Nn, 6, nm) or (6 Nn, nm) on all
        grids of the model (basic frame, deck units, as :meth:`modes` returns them); None without dampers."""
        if self.B is None:
            return None
        P = np.asarray(shapes, float).reshape(self.ndof, -1)
        Bh = P.T @ (self.B @ P)
        return 0.5 * (Bh + Bh.T)

    def reduced(self):
        Tf = self.T[:, self.free]
        return (Tf.T @ self.K @ Tf).tocsc(), (Tf.T @ self.M @ Tf).tocsc(), Tf

    @property
    def n_mode_dofs(self) -> int:
        """Size of the eigenvalue problem of :meth:`modes`: the analysis set, or every free DOF."""
        return int(self.free.size if self.aset is None else self.aset.size)

    def guyan(self):
        """``(Kaa, Maa, Ta)`` of the static (Guyan) reduction to the analysis set :attr:`aset`: the omitted DOFs
        follow ``u_o = -Koo^-1 Koa u_a``, ``Kaa = Ta^T K Ta``, ``Maa = Ta^T M Ta``.  The stiffness is exact, the
        inertia of the omitted DOFs is lumped along the static shapes, so no frequency is below the one of the
        full model."""
        if self._guyan is None:
            K, M, Tf = self.reduced()
            a = np.asarray(self.aset, int)
            o = np.setdiff1d(np.arange(K.shape[0]), a)
            R = np.zeros((K.shape[0], a.size))
            R[a, np.arange(a.size)] = 1.0
            if o.size:
                try:
                    lu = spla.splu(K[o][:, o].tocsc())
                except RuntimeError as exc:
                    raise NastranCardError("the stiffness of the omitted DOFs (ASET / OMIT) is singular: part of the "
                                           "model can move without strain when the analysis set is held",
                                           advice="Add DOFs of that part to the ASET cards, or use "
                                                  "nastran_reduction none.") from exc
                R[o] = -lu.solve(K[o][:, a].toarray())
            Ka, Ma = R.T @ (K @ R), R.T @ (M @ R)
            self._guyan = (0.5 * (Ka + Ka.T), 0.5 * (Ma + Ma.T), Tf @ R)
        return self._guyan

    def mass_summary(self) -> dict:
        """Rigid-body mass and centre of gravity of the whole model: ``Mrb = R^T M R`` with the six rigid-body
        modes about the basic origin (so CONM2 offsets and rotary terms count), ``x_cg = -Mrb[z,ry]/m_z``,
        ``y_cg = Mrb[z,rx]/m_z``, ``z_cg = Mrb[x,ry]/m_x``."""
        n = len(self.node_ids)
        Rb = np.zeros((n, 6, 6))
        x, y, z = self.nodes.T
        for k in range(3):
            Rb[:, k, k] = 1.0
            Rb[:, 3 + k, 3 + k] = 1.0
        Rb[:, 1, 3], Rb[:, 2, 3] = -z, y          # rotation about x: u = e_x cross r = (0, -z, y)
        Rb[:, 0, 4], Rb[:, 2, 4] = z, -x          # about y: (z, 0, -x)
        Rb[:, 0, 5], Rb[:, 1, 5] = -y, x          # about z: (-y, x, 0)
        Rb = Rb.reshape(-1, 6)
        Mrb = Rb.T @ (self.M @ Rb)
        m = np.diag(Mrb)[:3].copy()
        with np.errstate(divide="ignore", invalid="ignore"):
            cg = np.array([-Mrb[2, 4] / m[2], Mrb[2, 3] / m[2], Mrb[0, 4] / m[0]])
        return {"mass": float(m[2]), "mass_xyz": m, "cg": cg, "inertia_origin": Mrb[3:, 3:].copy(),
                **self.info.get("mass_parts", {})}

    def gpwg(self, ref=None) -> dict:
        """Grid-point-weight-generator style check of the assembled mass matrix (the 6 rigid-body modes about
        the reference point, ``Mrb = R^T M R``): total ``mass`` (WTMASS applied, as in Nastran's GPWG),
        ``mass_unscaled`` (``mass / WTMASS``), ``cg`` (basic), the inertia tensor about the reference point
        ``inertia_ref`` and about the cg ``inertia_cg`` (basic axes, positive diagonal, products of inertia
        negated, i.e. the rotational block of the mass matrix), its principal moments ``principal`` and axes
        ``axes`` (columns), and the three translational masses ``mass_xyz`` (equal unless a grid has direction-
        dependent mass).  ``ref``: ``None`` -> ``PARAM,GRDPNT`` of the deck (a grid id, 0 or absent: the basic
        origin), a grid id, or a 3-vector in basic coordinates."""
        ms = self.mass_summary()
        if ref is None:
            ref = self.deck.params.get("GRDPNT", "0") or "0"
            ref = int(float(ref))
        if np.ndim(ref) == 0:
            if int(ref) == 0:
                x0, label = np.zeros(3), "basic origin"
            else:
                hit = np.where(self.node_ids == int(ref))[0]
                if not hit.size:
                    raise ValueError(f"the reference grid {int(ref)} of the grid point weight table is not a grid of the deck")
                x0, label = self.nodes[hit[0]].copy(), f"grid {int(ref)}"
        else:
            x0, label = np.asarray(ref, float).reshape(3), "given point"
        m, cg = ms["mass"], ms["cg"]
        eye = np.eye(3)
        shift = lambda d: m * ((d @ d) * eye - np.outer(d, d))              # noqa: E731  parallel-axis term
        Jcg = ms["inertia_origin"] - shift(cg)
        Jcg = 0.5 * (Jcg + Jcg.T)
        Jref = Jcg + shift(cg - x0)
        w, V = np.linalg.eigh(Jcg)
        wt = float(self.info.get("wtmass", 1.0)) or 1.0
        return {"mass": m, "mass_unscaled": m / wt, "mass_xyz": ms["mass_xyz"], "cg": cg, "ref_point": x0,
                "ref_label": label, "cg_from_ref": cg - x0, "inertia_ref": Jref, "inertia_cg": Jcg,
                "principal": w, "axes": V}

    def gpwg_text(self, ref=None) -> str:
        """One-line summary of :meth:`gpwg` for logs / notes."""
        g = self.gpwg(ref)
        r = lambda v: np.array2string(np.asarray(v), precision=5, separator=", ")      # noqa: E731
        Jc = g["inertia_cg"]
        return (f"GPWG check (reference {g['ref_label']}): mass {g['mass']:.6g}"
                + (f" (= {g['mass_unscaled']:.6g} x WTMASS {g['mass'] / g['mass_unscaled']:.6g})"
                   if abs(g["mass"] - g["mass_unscaled"]) > 1e-12 * abs(g["mass"]) else "")
                + f", cg {r(g['cg'])} (from reference {r(g['cg_from_ref'])}), inertia about cg "
                  f"Ixx {Jc[0, 0]:.6g} Iyy {Jc[1, 1]:.6g} Izz {Jc[2, 2]:.6g} Ixy {-Jc[0, 1] + 0.0:.6g} Ixz {-Jc[0, 2] + 0.0:.6g} "
                  f"Iyz {-Jc[1, 2] + 0.0:.6g}, principal {r(g['principal'])}")

    def _solid_rotations(self, U):
        """Fill the rotations (basic) of grids that only solids use (no rotational stiffness) with the local
        rigid rotation of the translation field (``curl u / 2`` by least squares over the solid neighbours,
        :func:`flaap.structures.solid.rotations_from_translations`), for splines that read rotations.
        ``U`` (Nn,6,...) is changed in place and returned."""
        rn = self.info.get("solid_rot_nodes")
        if rn is None or not len(rn):
            return U
        from ..structures.solid import rotations_from_translations
        mask = np.zeros(len(self.node_ids), bool)
        mask[rn] = True
        tr = U[:, :3].reshape(len(self.node_ids), 3, -1)
        rot = rotations_from_translations(self.nodes, self.info["solid_conn"], tr, mask)
        U[rn, 3:] = rot[rn].reshape(U[rn, 3:].shape)
        return U

    def _check_drill_modes(self, full, f_hz, share=0.5):
        """Warn (once) about modes whose kinetic energy (unit generalized mass) is mostly CONM rotational inertia
        about the shell normal at grids that only have drilling stiffness there (``info['drill_mass']``)."""
        dm = self.info.get("drill_mass") or []
        if not dm or self.info.get("drill_modes"):
            return
        e = np.zeros(full.shape[1])
        for _, i, nn, In, _ in dm:
            e += In * (nn @ full[6 * i + 3:6 * i + 6]) ** 2
        bad = np.where(e > share)[0]
        self.info["drill_modes"] = [(int(j) + 1, float(f_hz[j]), float(e[j])) for j in bad]
        if bad.size:
            _fwarn("spurious drilling mode(s): " + ", ".join(f"mode {j + 1} ({f_hz[j]:.4g} Hz, {100 * e[j]:.0f} % of "
                                                             "its kinetic energy)" for j in bad[:6])
                   + f" in the normal-axis inertia of grid(s) {[g for g, *_ in dm][:8]}, which only the fictitious "
                   "shell drilling stiffness holds; attach the mass through an RBE2 / RBE3 patch, or drop that "
                   "inertia", stacklevel=3)

    def modes(self, nmodes: int, sigma: float = 0.0, name: str = "nastran_fe") -> ModalModel:
        """Lowest ``nmodes`` modes (fewer if the model has fewer finite modes, e.g. massless DOFs).  Grids that
        only solids use get rotations from the translations (:meth:`_solid_rotations`)."""
        red = self.aset is not None                        # Guyan reduction: dense matrices of the analysis set
        Kr, Mr, Tf = self.guyan() if red else self.reduced()
        n = Kr.shape[0]
        if n == 0:
            raise ValueError("the Nastran FE model has no free DOF (everything is constrained)")
        dense = red or n <= _DENSE_MAX
        rank = _mass_rank(Mr, dense=dense)                 # finite modes: DOFs without mass have none
        if dense:
            w2, v = _dense_modes(*((Kr, Mr) if red else (Kr.toarray(), Mr.toarray())), int(nmodes), sigma)
            dropped = max(0, w2.size - rank)
            w2, v = w2[:rank], v[:, :rank]
        else:
            k = min(int(nmodes), n - 1)
            dropped = max(0, k - rank)
            k = min(k, rank)
            try:
                w2, v = eigsh_det(Kr, k, Mr, sigma=sigma)
            except RuntimeError:                       # singular K - sigma M (mechanism): shift below zero
                s2 = -1e-6 * float(abs(Kr.diagonal()).max()) / max(float(abs(Mr.diagonal()).max()), 1e-300)
                try:
                    w2, v = eigsh_det(Kr, k, Mr, sigma=min(sigma, s2, -1.0))
                except RuntimeError:
                    raise NastranCardError(_SINGULAR, advice=_SINGULAR_ADVICE) from None
            o = np.argsort(w2)
            w2, v = w2[o], v[:, o]
        nm = w2.size
        self.info["finite_modes"], self.info["nonphysical_modes_dropped"] = rank, dropped
        full = Tf @ v
        gm = np.einsum("in,in->n", full, self.M @ full)
        full /= np.sqrt(gm)
        full = canonical_mode_signs(full)
        self._check_drill_modes(full, np.sqrt(np.maximum(w2, 0)) / (2 * np.pi))
        fe = FEModel(self.nodes, self.K, self.M, self.spc_dofs, name=name)
        return ModalModel(self.nodes, self._solid_rotations(full.reshape(-1, 6, nm)), np.sqrt(np.maximum(w2, 0)),
                          np.ones(nm),
                          fe=fe, name=name, labels=[f"mode{i + 1}" for i in range(nm)],
                          node_ids=self.node_ids.copy())

    def load_vector(self, sid: int | None = None) -> np.ndarray:
        """Full load vector (6 per grid, basic) of load set ``sid`` (default: the case control LOAD): FORCE,
        MOMENT and GRAV (``M a`` over the whole model) combined through LOAD cards."""
        d = self.deck
        sid = d.case.get("load") if sid is None else sid
        if sid is None:
            raise ValueError("no LOAD set given and none in the case control")
        F = np.zeros(self.ndof)
        lut = {int(g): i for i, g in enumerate(self.node_ids)}

        def axes(cid, x):
            f = d.frames[cid]
            return f.R if f.kind == "R" else f.axes_at(x)

        def add(s, scale):
            hit = False
            if s in d.load_other:
                raise NastranCardError(f"load set {s} uses load cards that are not supported: "
                                       f"{dict(d.load_other[s])} (supported: FORCE, MOMENT, GRAV, LOAD)")
            for kind, off in (("force", 0), ("moment", 3)):
                for g, cid, v in getattr(d, kind).get(s, []):
                    if g not in lut:
                        raise NastranCardError(f"{kind.upper()} of load set {s} on grid {g}, which no element uses")
                    F[6 * lut[g] + off:6 * lut[g] + off + 3] += scale * (axes(cid, self.nodes[lut[g]]).T @ v)
                    hit = True
            if s in d.grav:
                cid, a = d.grav[s]
                acc = np.zeros(self.ndof)
                ab = d.frames[cid].R.T @ a
                for k in range(3):
                    acc[k::6] = ab[k]
                F[:] += scale * (self.M @ acc)             # M includes WTMASS (as in Nastran)
                hit = True
            if s in d.load:
                S, parts = d.load[s]
                for si, li in parts:
                    add(li, scale * S * si)
                hit = True
            if not hit:
                raise ValueError(f"load set {s} not found")

        add(int(sid), 1.0)
        return F

    def static(self, F=None, sid: int | None = None) -> np.ndarray:
        """Displacements (Nn,6, basic) of the linear static solution for the full load vector ``F`` or load set
        ``sid``."""
        if self.info.get("spc_enforced"):
            raise NastranCardError("the selected SPC set has enforced (non-zero) displacements: not supported in "
                                   "the static solution")
        F = self.load_vector(sid) if F is None else np.asarray(F, float)
        rem = self.info.get("removed")
        if rem is not None and len(rem):
            fr = self.T[:, rem].T @ F
            if np.abs(fr).max() > 1e-9 * max(float(np.abs(F).max()), 1e-300):
                _fwarn(f"loads on {int((np.abs(fr) > 0).sum())} DOFs without stiffness (e.g. moments on grids "
                       "that only solids use) are dropped", stacklevel=2)
        Kr, _, Tf = self.reduced()
        if self._lu is None:
            try:
                self._lu = spla.splu(Kr)
            except RuntimeError:
                raise NastranCardError(_SINGULAR, advice=_SINGULAR_ADVICE) from None
        u = Tf @ self._lu.solve(Tf.T @ F)
        return self._solid_rotations(u.reshape(-1, 6))


_ASET_MAX = 4000                  # largest analysis set of a Guyan reduction (its matrices are dense)


def reduction_sets(deck) -> tuple[dict, dict]:
    """``(kept, omitted)``: ``{grid: {components 0-5}}`` of the reduction cards of ``deck``.  ``kept``: ASET, BSET,
    CSET and SUPORT (Nastran puts the r-set into the analysis set); ``omitted``: OMIT.  QSET (component modes,
    generalized coordinates of a superelement) has no equivalent and raises."""
    kept, omitted = {}, {}
    if any(n.startswith("QSET") for n, _ in deck.reduction):
        raise NastranCardError("QSET / QSET1 (component mode synthesis) is not supported by the reduction",
                               advice="Use nastran_reduction none: FLAAP then solves the full model.")
    for name, d in deck.reduction:
        into = omitted if name.startswith("OMIT") else kept
        try:
            if name.startswith("SUPORT"):                          # G1 C1 G2 C2 ... (SUPORT1: set id first)
                q = d[1:] if name == "SUPORT1" else d
                rows = [(int(q[k]), q[k + 1]) for k in range(0, len(q) - 1, 2) if q[k].strip()]
            elif name.endswith("1"):                               # C G1 G2 ... | C G1 THRU G2
                ids = [x.strip().upper() for x in d[1:] if x.strip()]
                if "THRU" in ids:
                    if len(ids) != 3 or ids[1] != "THRU":
                        raise ValueError("THRU must have the form 'G1 THRU G2'")
                    ids = [g for g in range(int(ids[0]), int(ids[2]) + 1) if g in deck.grids]
                rows = [(int(g), d[0]) for g in ids]
            else:                                                  # G1 C1 G2 C2 G3 C3 G4 C4
                rows = [(int(d[k]), d[k + 1] if k + 1 < len(d) else "") for k in range(0, len(d), 2) if d[k].strip()]
        except (ValueError, IndexError) as exc:
            raise NastranCardError(f"{name} {' '.join(d)}: {exc}") from exc
        for g, c in rows:
            into.setdefault(g, set()).update(_comps(c))
    return kept, omitted


def set_guyan(fe: NastranFE) -> dict:
    """Select the analysis set of ``fe`` from the reduction cards of its deck (MSC QRG: with ASET the DOFs not named
    are omitted; with OMIT alone the DOFs not named are kept).  Returns ``{"n_aset", "n_omit", "n_outside"}``;
    ``n_outside``: named DOFs that are constrained, dependent or without stiffness and so cannot be in the set."""
    kept, omitted = reduction_sets(fe.deck)
    if not any(not n.startswith("SUPORT") for n, _ in fe.deck.reduction):
        raise NastranCardError("the deck has no ASET / OMIT card, so there is no analysis set to reduce the model to",
                               advice="Add ASET1 cards to the deck, or use nastran_reduction none.")
    lut = {int(g): i for i, g in enumerate(fe.node_ids)}
    dofs = np.asarray(fe.ind_dofs)[np.asarray(fe.free)]
    pos = {int(k): j for j, k in enumerate(dofs)}

    def place(sets):
        ask = [6 * lut[g] + c if g in lut else -1 for g, cs in sets.items() for c in cs]
        hit = {pos[k] for k in ask if k in pos}
        return hit, len(ask) - len(hit)
    a, n_out = place(kept)
    o, no = place(omitted)
    both = a & o
    if both:
        bad = [(int(fe.node_ids[dofs[j] // 6]), int(dofs[j] % 6 + 1)) for j in sorted(both)[:5]]
        raise NastranCardError(f"DOFs (grid, component) {bad} are in both an ASET / SUPORT and an OMIT card")
    named = any(not n.startswith(("OMIT", "SUPORT")) for n, _ in fe.deck.reduction)
    if not named:
        a = set(range(dofs.size)) - o
    if not a:
        raise NastranCardError("the analysis set of the ASET / OMIT cards has no free DOF",
                               advice="Name DOFs that are not constrained, or use nastran_reduction none.")
    if len(a) > _ASET_MAX:
        raise NastranCardError(f"the analysis set has {len(a)} DOFs; the reduced matrices are full, and the limit is "
                               f"{_ASET_MAX}", advice="Use nastran_reduction none: FLAAP then solves the full model.")
    fe.aset, fe._guyan = np.array(sorted(a), int), None
    fe.info["reduction"] = {"n_aset": len(a), "n_omit": int(dofs.size - len(a)), "n_outside": int(n_out + no)}
    return fe.info["reduction"]


def _mass_rank(M, dense: bool = True) -> int:
    """Number of finite modes of the pencil (K, M): the numerical rank of the (positive semi-definite) mass
    matrix.  A DOF without mass (a lumped model without rotary inertia, an RBE3 / dependent DOF) has no mode;
    the eigensolver still returns it as a 'mode' at omega^2 ~ 1e15 and above, with a generalized mass ~ 1e-26
    that normalises to garbage.  Large models (sparse path) use the count of DOFs with mass (an upper bound
    that is exact for a diagonal M)."""
    if dense:
        Md = M.toarray() if sp.issparse(M) else np.asarray(M)
        ev = sla.eigvalsh(Md)
        return int((ev > 1e-12 * max(float(ev.max()), 1e-300)).sum())
    return int((np.abs(M.diagonal()) > 0).sum())


def _dense_modes(K, M, n, sigma):
    """Shift-invert dense eigensolution ``M v = mu (K - sigma M) v``, ``omega^2 = sigma + 1/mu``: works with a
    singular (lumped, no rotary inertia) M; DOFs without mass give mu = 0 and are not modes."""
    md = float(np.abs(np.diag(M)).max()) or 1.0
    kd = float(np.abs(np.diag(K)).max()) or 1.0
    best = None
    for sg in (sigma, -1.0, -1e-6 * kd / md, -1e-3 * kd / md):
        try:
            mu, v = sla.eigh(M, K - sg * M)
        except (np.linalg.LinAlgError, ValueError):
            continue
        kds = float(np.abs(np.diag(K - sg * M)).max()) or 1.0
        ok = mu > 1e-10 * md / kds                 # 1/mu below 1e10 x the largest K/M diagonal ratio: finite modes
        mu, v = mu[ok], v[:, ok]
        w2 = sg + 1.0 / mu
        o = np.argsort(w2)[:n]
        w2, v = w2[o], v[:, o]
        # K - sigma M of a free-free model is singular, yet its Cholesky factor may still "succeed" on round-off
        # (aerobeam: smallest eigenvalue -7e-8 of 8e9) and return non-modes: accept a shift only if the pairs
        # satisfy K v = w2 M v (relative residual), otherwise try the next shift.
        res = np.linalg.norm(K @ v - (M @ v) * w2, axis=0) / ((kd + np.abs(w2) * md) * np.linalg.norm(v, axis=0))
        r = float(res.max()) if res.size else 0.0
        if r < 1e-8:
            return w2, v
        if best is None or r < best[0]:
            best = (r, w2, v)
    if best is not None:
        _fwarn(f"dense eigensolution: the best shift leaves a relative residual {best[0]:.2g} (K v = w^2 M v); "
               "the modes may be inaccurate (ill-conditioned K / M)", stacklevel=3)
        return best[1], best[2]
    raise ValueError("K - sigma M is singular for every shift tried (a free mechanism without mass?)")


def _expand(sets, adds, sid, kind, seen=None):
    seen = set() if seen is None else seen
    if sid in seen:
        raise NastranCardError(f"{kind}ADD {sid} refers to itself")
    seen.add(sid)
    if sid in adds:
        out = list(sets.get(sid, []))
        for s in adds[sid]:
            if s not in sets and s not in adds:
                raise NastranCardError(f"{kind}ADD {sid} refers to {kind} set {s}, which is not defined")
            out += _expand(sets, adds, s, kind, seen)
        return out
    return list(sets.get(sid, []))


_RIGID_MOTIONS = ("surge", "lateral", "plunge", "roll", "pitch", "yaw")


def spc_set_freedom(deck: "NastranDeck | str") -> list[dict]:
    """The SPC sets of a deck and the rigid-body motions each one leaves free (for picking the set of a half model):
    ``[{"sid", "selected" (the case control's set), "holds" (text: grids and components), "free" [motions]}]``.
    A motion (surge, lateral, plunge: translation along x, y, z; roll, pitch, yaw: rotation about x, y, z through the
    origin) is held when it moves a constrained component of a constrained grid.  The components are taken in the
    basic axes (a grid with an output frame CD is reported as such, ``cd`` true); GRID PS constraints are added to
    every set.  Empty for a deck without SPC sets."""
    if isinstance(deck, str):
        deck = read_fe_deck(deck)
    defined = sorted(set(deck.spc) | set(deck.spcadd))
    if not defined:
        return []
    pts = np.array(list(deck.grids.values()), float) if deck.grids else np.zeros((1, 3))
    L = max(float(np.ptp(pts, axis=0).max()), 1e-9)
    out = []
    for sid in defined:
        try:
            items = _expand(deck.spc, deck.spcadd, sid, "SPC")
        except NastranCardError:
            continue
        comps: dict = {}
        for g, c in list(items) + [(g, c) for g, c in deck.ps.items()]:
            comps.setdefault(int(g), set()).update(int(x) for x in (c if isinstance(c, (list, tuple, set)) else _comps(c)))
        held = set()
        for g, cs in comps.items():
            r = np.asarray(deck.grids.get(g, (0.0, 0.0, 0.0)), float)
            for j in range(6):
                t = np.zeros(3)
                if j < 3:
                    t[j] = 1.0
                    u = np.concatenate([t, np.zeros(3)])
                else:
                    t[j - 3] = 1.0
                    u = np.concatenate([np.cross(t, r) / L, t])
                if any(abs(u[c]) > 1e-6 for c in cs):
                    held.add(j)
        by: dict = {}
        for g, cs in sorted(comps.items()):
            by.setdefault("".join(str(c + 1) for c in sorted(cs)), []).append(g)
        holds = ", ".join(f"{'grid' if len(gs) == 1 else 'grids'} {_number_list(gs, 6)} (components {c})" for c, gs in by.items())
        out.append({"sid": int(sid), "selected": deck.case.get("spc") == sid, "holds": holds,
                    "free": [m for j, m in enumerate(_RIGID_MOTIONS) if j not in held],
                    "cd": any(g in deck.cd for g in comps)})
    return out


def spc_sets_text(sets: list[dict]) -> str:
    """One sentence on the SPC sets of :func:`spc_set_freedom` (which leaves which rigid motions free)."""
    def one(s):
        free = ", ".join(s["free"]) or "no rigid motion"
        return f"SPC {s['sid']}{' (case control)' if s['selected'] else ''} holds {s['holds']} and leaves {free} free"
    return "The deck's constraint sets: " + "; ".join(one(s) for s in sets) + "."


def _select_set(kind, arg, deck, sets, adds):
    """``(sid or None, how)`` of the SPC / MPC set to apply (see :func:`build_nastran_fe`)."""
    defined = set(sets) | set(adds)
    if arg is not None:
        if int(arg) and int(arg) not in defined:
            raise InputError(f"The deck defines no {kind} set {int(arg)} (it has {_number_list(sorted(defined)) or 'none'}).",
                             field_name="spc_set" if kind == "SPC" else "structure_file",
                             hint=f"spc_set {min(defined)}" if kind == "SPC" and defined else None)
        return (int(arg) or None), "argument"
    cc = deck.case.get(kind.lower())
    if cc is not None:
        if cc not in defined:
            raise NastranCardError(f"case control {kind} = {cc}, but the deck defines no {kind} set {cc} "
                                   f"(sets: {_number_list(sorted(defined)) or 'none'})")
        return cc, "case control"
    if not defined:
        return None, "none"
    top = sorted(defined - {s for v in adds.values() for s in v})
    if deck.has_case:
        if kind == "SPC" and not deck.ps:
            raise NastranCardError(f"the deck defines SPC set(s) {_number_list(sorted(defined))} but its case control selects none: "
                                   "the model would run free-free.  Add 'SPC = n' to the case control (or remove the "
                                   "SPC cards for an intended free-free model)")
        _fwarn(f"{kind} set(s) {_number_list(sorted(defined))} defined but not selected in the case control: not applied "
               f"(as in Nastran){'; GRID PS constraints apply' if kind == 'SPC' else ''}", stacklevel=4)
        return None, "not selected"
    if len(top) == 1:
        _fwarn(f"bulk data without case control: {kind} set {top[0]} applied (the only one)", notice=True,
               stacklevel=4)
        return top[0], "only set"
    raise NastranCardError(f"bulk data without case control defines several {kind} sets {top}: put the deck in a "
                           f"run deck with '{kind} = n' in the case control")


def _constraints(deck, lut, X, Lam, ndof, mpc_sid):
    """Sparse ``G`` (ndof x n_ind, global components) with ``u_g = G u_ind`` from RBE2 / RBE3 / RBAR / MPC
    (chains resolved), the independent and the dependent global DOFs."""
    rows, cols, vals, dep = [], [], [], {}

    def B(i):
        return None if Lam[i] is None else _blk(Lam[i])

    def to_glob(i, Mb):                        # rows in basic comps of grid i -> global comps
        b = B(i)
        return Mb if b is None else b @ Mb

    def from_glob(j, Mb):                      # columns acting on basic comps of grid j -> global comps
        b = B(j)
        return Mb if b is None else Mb @ b.T

    gids = {i: g for g, i in lut.items()}

    def eq(d_dof, coefs, what):
        if d_dof in dep:
            raise NastranCardError(f"grid {gids[d_dof // 6]} comp {d_dof % 6 + 1} is dependent in {dep[d_dof]} "
                                   f"and in {what}")
        dep[d_dof] = what
        for j, c in coefs:
            if c != 0.0:
                rows.append(d_dof), cols.append(j), vals.append(c)

    for eid, gn, cm, gms in deck.rbe2:
        i = lut[gn]
        for g in gms:
            k = lut[g]
            Rk = from_glob(i, to_glob(k, _link(X[k] - X[i])))       # u_k = u_i + th_i x (x_k - x_i)
            for c in cm:
                eq(6 * k + c, [(6 * i + j, Rk[c, j]) for j in range(6)], f"RBE2 {eid}")
    for eid, ref, refc, groups in deck.rbe3:
        r = lut[ref]
        Srows, W, idx = [], [], []
        # rotation weights scaled by the mean squared distance - only used for rotational components
        dist = [np.linalg.norm(X[lut[g]] - X[r]) for _, _, gs in groups for g in gs]
        Lc2 = float(np.mean(np.square(dist))) or 1.0            # all grids at the reference point: no length to scale
        for wt, comps, gs in groups:
            for g in gs:
                k = lut[g]
                S = to_glob(k, _link(X[k] - X[r]))
                for c in comps:
                    Srows.append(S[c]), W.append(wt * (Lc2 if c >= 3 else 1.0)), idx.append(6 * k + c)
        S, W = np.array(Srows), np.array(W)
        N = S.T @ (W[:, None] * S)
        if np.linalg.matrix_rank(N) < 6:
            raise NastranCardError(f"RBE3 {eid}: independent grids do not define all 6 rigid-body motions")
        Gm = to_glob(r, np.linalg.solve(N, S.T * W[None, :]))      # (6, nind)
        for c in refc:
            eq(6 * r + c, [(idx[j], Gm[c, j]) for j in range(len(idx))], f"RBE3 {eid}")
    for eid, ga, gb, cna, cnb, cma, cmb in deck.rbar:
        a, b = lut[ga], lut[gb]
        if not cna and not cnb:
            cna = "123456"
        R12 = np.vstack([to_glob(a, np.eye(6)), to_glob(b, _link(X[b] - X[a]))])     # (12, 6): q basic at A
        ind = [c for c in _comps(cna)] + [6 + c for c in _comps(cnb)]
        if len(ind) != 6:
            raise NastranCardError(f"RBAR {eid}: CNA + CNB must name 6 independent components (got {len(ind)})")
        dl = [c for c in _comps(cma)] + [6 + c for c in _comps(cmb)]
        if not cma and not cmb:
            dl = [c for c in range(12) if c not in ind]
        if set(dl) & set(ind):
            raise NastranCardError(f"RBAR {eid}: a component is both independent and dependent")
        RI = R12[ind]
        if np.linalg.cond(RI) > 1e12:
            raise NastranCardError(f"RBAR {eid}: the independent components do not define a rigid-body motion")
        C = R12[dl] @ np.linalg.inv(RI)
        gdof = lambda c: 6 * (a if c < 6 else b) + c % 6  # noqa: E731
        for r_, c in enumerate(dl):
            eq(gdof(c), [(gdof(ind[j]), C[r_, j]) for j in range(6)], f"RBAR {eid}")
    for eid, indp, depp in deck.rbe1:                               # RBE1: 6 independent comps -> rigid motion
        ind = [(g, c) for g, cs in indp for c in cs]
        if len(ind) != 6:
            raise NastranCardError(f"RBE1 {eid}: the independent components (GNi / CNi) must be 6 (got {len(ind)})")
        ref = lut[ind[0][0]]
        Rk = lambda g: to_glob(lut[g], _link(X[lut[g]] - X[ref]))   # noqa: E731  q (basic at ref) -> u_g (global comps)
        RI = np.array([Rk(g)[c] for g, c in ind])
        if np.linalg.cond(RI) > 1e12:
            raise NastranCardError(f"RBE1 {eid}: the independent components do not define a rigid-body motion")
        RIinv = np.linalg.inv(RI)
        for g, cs in depp:
            for c in cs:
                row = Rk(g)[c] @ RIinv
                eq(6 * lut[g] + c, [(6 * lut[ig] + ic, row[j]) for j, (ig, ic) in enumerate(ind)], f"RBE1 {eid}")
    if mpc_sid is not None:
        for terms in _expand(deck.mpc, deck.mpcadd, mpc_sid, "MPC"):
            g1, c1, a1 = terms[0]
            if not 1 <= c1 <= 6 or a1 == 0.0:
                raise NastranCardError(f"MPC {mpc_sid}: first term (grid {g1}, comp {c1}) must be a grid component "
                                       "with a non-zero coefficient")
            d1 = 6 * lut[g1] + c1 - 1
            co = []
            for g, c, a in terms[1:]:
                if not 1 <= c <= 6:
                    raise NastranCardError(f"MPC {mpc_sid}: component {c} of grid {g} (scalar points not supported)")
                j = 6 * lut[g] + c - 1
                if j == d1:
                    raise NastranCardError(f"MPC {mpc_sid}: dependent DOF also on the right-hand side")
                co.append((j, -a / a1))
            eq(d1, co, f"MPC {mpc_sid}")
    depa = np.array(sorted(dep), int)
    C = sp.csr_matrix((vals, (rows, cols)), shape=(ndof, ndof))
    isdep = np.zeros(ndof, bool)
    isdep[depa] = True
    G = (sp.diags((~isdep).astype(float)) + C).tocsr()
    for _ in range(20):                                             # resolve chains: G <- G G
        if not G[:, depa].nnz:
            break
        G = (G @ G).tocsr()
        G.eliminate_zeros()
    else:
        raise NastranCardError("circular rigid-element / MPC dependency")
    ind = np.where(~isdep)[0]
    return G[:, ind].tocsr(), ind, depa


def _bar_props(deck, b):
    """Property dict of a CBAR / CBEAM (BAROR defaults)."""
    pid = b["pid"] or deck.baror.get("pid", "") or str(b["eid"])
    p = deck.pbar.get(int(pid))
    where = f"{b['card']} {b['eid']}"
    if p is None:
        raise NastranCardError(f"{where}: property {pid} is not defined (PBAR / PBEAM / PBARL / PBEAML)")
    if p.get("bad"):
        raise NastranCardError(f"{where}: {p['card']} {pid} section TYPE {p['type']} is not supported (supported: "
                               f"{', '.join(_NDIM)}); give the section as PBAR / PBEAM properties")
    if b["card"] == "CBAR" and p["card"] not in ("PBAR", "PBARL"):
        raise NastranCardError(f"{where}: property {pid} is a {p['card']}")
    if b["card"] == "CBEAM" and p["card"] not in ("PBEAM", "PBEAML"):
        raise NastranCardError(f"{where}: property {pid} is a {p['card']}")
    return p


def _material_1d(deck, mid, where):
    m = deck.mats.get(mid)
    if m is None or m["kind"] != "MAT1":
        kind = deck.mat_card.get(mid, "not defined")
        raise NastranCardError(f"{where}: material {mid} ({kind}): 1-D elements need a MAT1")
    return m


def _drill_inertia(deck, lut, X, shell_rot, Kc, Mc, pos, ok, lam, coplanar=0.996, ratio=10.0):
    """Shell grids whose rotation about the shell normal is held only by the fictitious drilling penalty but
    carries non-shell inertia about that normal.

    Candidates: grids where all shells lie within ~5 deg of one plane and whose three rotations are free
    independent DOFs (``ok``).  ``Mc`` / ``Kc``: non-shell mass and full stiffness reduced to the independent
    DOFs (``T^T M T``), so a CONM / CMASS on the grid and a mass hung off it by a rigid arm (RBE2 / RBAR / MPC)
    both count.  A grid is flagged when ``I_n = n^T Mc_rr n > 0`` and ``n^T Kc_rr n`` is at most ``ratio`` times
    the shells' own normal-rotation stiffness ``n^T K_shell,rr n`` (the drilling term), i.e. no beam, spring,
    bush or rigid patch adds real stiffness about the normal.  Returns ``[(grid, index, normal, I_n,
    f_bound)]`` with ``f_bound = sqrt(n^T Kc_rr n / I_n) / 2 pi`` (Rayleigh bound of the spurious mode)."""
    n = len(lut)
    mdiag = Mc.diagonal()
    rot = 6 * np.arange(n)[:, None] + 3 + np.arange(3)[None, :]
    col = pos[rot]
    free = np.all(col >= 0, axis=1)
    free[free] = np.all(ok[col[free]], axis=1)
    tiny = 1e-12 * max(float(np.abs(mdiag).max()) if mdiag.size else 0.0, 1e-300)
    cand = np.where(free)[0]
    cand = cand[np.abs(mdiag[col[cand]]).max(axis=1) > tiny] if cand.size else cand
    if not cand.size:
        return []
    acc, nmin, ref = np.zeros((n, 3)), np.full(n, 2.0), np.zeros((n, 3))
    normals = []
    for kind in ("quad", "tri"):
        els = deck.shells[kind]
        if not els:
            continue
        conn = np.array([[lut[g] for g in e[2]] for e in els])
        P = X[conn]
        nv = (np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 1]) if kind == "quad"
              else np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]))
        nv /= np.maximum(np.linalg.norm(nv, axis=1), 1e-300)[:, None]
        normals.append((conn, nv))
        for c in range(conn.shape[1]):
            ref[conn[:, c]] = nv
    if not normals:
        return []
    for conn, nv in normals:
        for c in range(conn.shape[1]):
            s = np.sign(np.einsum("ij,ij->i", nv, ref[conn[:, c]]))
            np.add.at(acc, conn[:, c], s[:, None] * nv)
    nrm = acc / np.maximum(np.linalg.norm(acc, axis=1), 1e-300)[:, None]
    for conn, nv in normals:
        for c in range(conn.shape[1]):
            np.minimum.at(nmin, conn[:, c], np.abs(np.einsum("ij,ij->i", nv, nrm[conn[:, c]])))
    node_ids = sorted(lut, key=lut.get)
    out = []
    for i in cand:
        if nmin[i] > 1.5 or nmin[i] < coplanar:
            continue
        nn = nrm[i]
        kdr = float(nn @ shell_rot[i] @ nn)
        nc = lam(i) @ nn                                  # the independent rotations are in the grid's CD frame
        cc = col[i]
        In = float(nc @ Mc[cc][:, cc].toarray() @ nc)
        kn = float(nc @ Kc[cc][:, cc].toarray() @ nc)
        if In <= tiny or kdr <= 0.0 or kn > ratio * kdr:
            continue
        out.append((int(node_ids[i]), int(i), nn, In, float(np.sqrt(max(kn, 0.0) / In) / (2 * np.pi))))
    return sorted(out, key=lambda r: r[4])


def build_nastran_fe(deck: NastranDeck | str, spc: int | None = None, lumped: bool | None = None,
                     drill: float | None = None, coupling: bool = True, rotary: bool = False,
                     chunk: int = 4000, unsupported: str = "error", mpc: int | None = None,
                     corner_thickness: str = "mean", tri_shear: bool = True,
                     recovery_ids=(), recover_all=False, laminate_shear="energy", stress=False,
                     reduction: str = "none", grids=()) -> NastranFE:
    """Assemble the FE model of ``deck`` (path or :class:`NastranDeck`).

    ``grids``: ids of further GRIDs to keep although no element uses them (a fixed grid in the SET1 of a spline).
    ``recovery_ids`` retains selected element matrices for static recovery; ``stress`` the section data of every
    element for :mod:`flaap.stress`.
    ``recover_all`` stores every element's stiffness and scaled mass for
    grid point forces. Leave off for large decks unless actually needed.
    ``spc`` / ``mpc``: set id (0 = none; default: the case control's ``SPC = n`` / ``MPC = n``; a bare bulk file
    with a single set uses it; a run deck whose case control selects no SPC while SPC sets exist is an error,
    since it would run free-free).  GRID / GRDSET PS always apply.  ``lumped``: lumped mass (default from
    ``PARAM COUPMASS``: lumped unless > 0); ``coupling``: include MID4 / laminate B; ``rotary``: rotary inertia
    of the shells (Nastran lumped mass has none); ``unsupported``: ``error`` (default) or ``ignore`` (warning)
    for cards that are not modelled.  ``drill``: drilling penalty factor of the shells (default ``1e-6 K6ROT``
    from ``PARAM K6ROT``, default 100, as the MSC Nastran penalty on the normal rotation).
    ``corner_thickness``: ``mean`` (default) = a CQUAD4 / CTRIA3 with T1..Tn takes the mean of its corner
    thicknesses as its constant thickness (membrane, bending ``t^3``, shear, mass); ``interp`` interpolates the
    corner thicknesses to the quad's integration points (see *Corner thickness* in the module docstring).
    ``tri_shear``: CTRIA3 / CTRIAR bending is shear-flexible (:func:`dst_bending`, default); False = DKT
    (Kirchhoff, too stiff for thick triangles).  ``laminate_shear``: ``energy`` (default since 2026-12-16; the
    complementary shear energy of the ply stresses of a unit bending, which reproduces the MSC Nastran Reference
    Guide ch. 4 formula (4-8 .. 4-13) within 1.2 % on the nine N2A BWB laminates), ``mean`` (5/6 sum G t: a
    PCOMP whose faces have no G1Z / G2Z has rigid faces and this sum is 4 orders too stiff for a sandwich; kept
    to repeat older runs) or ``parabolic``."""
    # reduction: ``guyan`` = the modes come from the analysis set of the ASET / OMIT cards (:func:`set_guyan`);
    # ``none`` (default) = the full model.  Static solutions use the full stiffness in both cases (the static
    # reduction with the loads of the omitted DOFs gives the same displacements).
    if laminate_shear not in ("mean", "energy", "parabolic"):
        raise ValueError("laminate_shear must be mean, energy or parabolic")
    if reduction not in ("none", "guyan"):
        raise ValueError(f"reduction = {reduction!r}: 'none' or 'guyan'")
    if corner_thickness not in ("mean", "interp"):
        raise ValueError(f"corner_thickness = {corner_thickness!r}: 'mean' or 'interp'")
    if isinstance(deck, (str, os.PathLike)):
        deck = read_fe_deck(str(deck))
    if unsupported not in ("error", "ignore"):
        raise ValueError(f"unsupported = {unsupported!r}: 'error' or 'ignore'")
    if deck.unsupported:
        if unsupported == "error":
            raise UnsupportedCardsError(unsupported_message(deck.path, deck.unsupported), deck.unsupported)
        _fwarn(unsupported_message(deck.path, deck.unsupported, ignored=True), stacklevel=2)
    red = sorted(n for n in deck.skipped if n in _REDUCTION)
    sup = [n for n in red if n.startswith("SUPORT")]
    cut = [n for n in red if n not in sup]
    if cut and reduction == "none":
        _fwarn(f"{', '.join(cut)} ignored: FLAAP solves the full model. nastran_reduction guyan reduces the modes to "
               "the analysis set of the deck, as Nastran does", notice=True, stacklevel=2)
    if sup and reduction == "none":
        _fwarn(f"{', '.join(sup)} ignored: the modes are those of the full model", notice=True, stacklevel=2)
    if deck.missing_includes:
        raise NastranCardError(f"INCLUDE files not found: {_number_list(deck.missing_includes)}.",
                               advice="Put the included files next to the deck or correct the INCLUDE paths.")
    if lumped is None:
        lumped = _f(deck.params.get("COUPMASS", "-1") or "-1") <= 0
    wtmass = _f(deck.params.get("WTMASS", "1.0") or "1.0")
    k6 = (deck.params.get("K6ROT", "") or "").strip().upper()
    k6rot = 100.0 if k6 in ("", "AUTO") else _f(k6)
    if drill is None:                       # MSC QRG PARAM K6ROT: penalty 1e-6 K6ROT 1/2 int G (th_z - om_z)^2 t dA
        drill = 1e-6 * k6rot
    # ---------------------------------------------------------- grids
    used = set()
    for kind in ("quad", "tri"):
        for e in deck.shells[kind]:
            used.update(e[2])
    for e in deck.solids:
        used.update(g for g in e[3] if g)
    for e in deck.shear:
        used.update(e[2])
    for c in deck.conm2 + deck.conm1:
        used.add(c["g"])
    for _, gn, _, gms in deck.rbe2:
        used.add(gn), used.update(gms)
    for _, ref, _, groups in deck.rbe3:
        used.add(ref)
        for _, _, gs in groups:
            used.update(gs)
    for r in deck.rbar:
        used.update(r[1:3])
    for _, indp, depp in deck.rbe1:
        used.update(g for g, _ in indp), used.update(g for g, _ in depp)
    for b in deck.bars + deck.rods:
        used.update((b["ga"], b["gb"]))
    for b in deck.bush:
        used.update(g for g in (b["ga"], b["gb"]) if g)
    for s in deck.springs + deck.cmass:
        used.update(g for g in (s["g1"], s["g2"]) if g)
    for ge in deck.genel:
        used.update(g for g, _ in ge["ui"] + ge["ud"])
    for eqs in deck.mpc.values():
        for terms in eqs:
            used.update(g for g, _, _ in terms)
    loose = {int(g) for g in grids if int(g) in deck.grids} - used
    used |= loose
    node_ids = np.array(sorted(used), int)
    lut = {int(g): i for i, g in enumerate(node_ids)}
    missing = [g for g in node_ids if g not in deck.grids]
    if missing:
        unres = [g for g in missing if g in deck.unresolved]
        who = _grid_users(deck, missing[:5])
        ids = f"GRID {_number_list(missing, 5)}"
        raise NastranCardError(
            f"{_id_phrase('grid', missing).capitalize()} {'is' if len(missing) == 1 else 'are'} used by "
            f"{who or 'the elements'} but "
            f"{'has' if len(missing) == 1 else 'have'} no GRID card"
            + (f" ({len(unres)} of them with an undefined CP frame)" if unres else "") + ".",
            advice=f"Define {ids} in the deck (GRID id, cp, x, y, z) or correct the node numbers of the element "
                   f"that uses {'it' if len(missing) == 1 else 'them'}.")
    X = np.array([deck.grids[g] for g in node_ids]) if len(node_ids) else np.zeros((0, 3))
    ndof = 6 * len(node_ids)
    Lam = [None] * len(node_ids)
    for g, cdid in deck.cd.items():
        if g in lut and cdid:
            if cdid not in deck.frames:
                raise NastranCardError(f"GRID {g}: output frame CD {cdid} is not defined")
            Lam[lut[g]] = deck.frames[cdid].axes_at(X[lut[g]])
    has_cd = any(L is not None for L in Lam)

    def lam(i):
        return np.eye(3) if Lam[i] is None else Lam[i]

    rk, ck, vk, rm, cm, vm = [], [], [], [], [], []
    mass_parts = {"shell": 0.0, "conm2": 0.0}

    recovery = {}
    requested = set(recovery_ids)
    if deck.skipped.get("MONPNT3"):
        from .nastran_monitors import read_monitor_cards
        mon = read_monitor_cards(deck.path)
        for card in mon.cuts:
            requested.update(mon.sets.get(card["elements"], ()))

    element_matrices = {}
    stress_data = []

    def remember(eid, dofs, Ke, Me):
        if eid is None or eid in element_matrices:
            raise NastranCardError(f"Force recovery requires a unique element ID, got {eid}")
        element_matrices[eid] = (np.array(dofs, copy=True),
                                 None if Ke is None else .5*(Ke+Ke.T),
                                 None if Me is None else .5*wtmass*(Me+Me.T))

    def add(dofs, Ke=None, Me=None, eid=None):
        if recover_all:
            remember(eid, dofs, Ke, Me)
        if eid in requested and Ke is not None:
            recovery[eid] = (np.copy(dofs), np.copy(Ke))
        dofs = np.asarray(dofs)
        n = dofs.size
        r, c = np.repeat(dofs, n), np.tile(dofs, n)
        if Ke is not None:
            rk.append(r), ck.append(c), vk.append(np.asarray(Ke).ravel())
        if Me is not None:
            rm.append(r), cm.append(c), vm.append(np.asarray(Me).ravel())

    def part(key, m):
        mass_parts[key] = mass_parts.get(key, 0.0) + m

    rb, cb, vb = [], [], []                                        # viscous damping B (dampers)
    damp_count, damp_skip = {}, []

    def add_b(dofs, Be):
        dofs = np.asarray(dofs)
        n = dofs.size
        rb.append(np.repeat(dofs, n)), cb.append(np.tile(dofs, n)), vb.append(np.asarray(Be, float).ravel())

    # ---------------------------------------------------------- shells
    sections = {}
    shell_rot = np.zeros((len(node_ids), 3, 3))
    tri_node = np.zeros(len(node_ids), bool)

    def section(pid, where):
        if pid in sections:
            return sections[pid]
        mats = deck.mats

        def mat(mid, what):
            if mid not in mats:
                kind = deck.mat_card.get(mid)
                raise NastranCardError(f"{where}: {what} material {mid} "
                                       + (f"is a {kind} card (not supported)" if kind else "is not defined"))
            return mats[mid]

        if pid in deck.pshell:
            ps = deck.pshell[pid]
            T = ps["t"]
            A = np.zeros((3, 3)); D = np.zeros((3, 3)); S = np.zeros((2, 2)); Bc = None
            if ps["mid1"]:
                A = T * mat(ps["mid1"], "MID1")["G"]
            if ps["mid2"] > 0:
                D = ps["bend"] * T ** 3 / 12.0 * mat(ps["mid2"], "MID2")["G"]
            if ps["mid3"]:
                S = ps["ts"] * T * mat(ps["mid3"], "MID3")["Gs"]
            elif ps["mid2"] > 0:                                 # no MID3: thin (stiff shear)
                S = 1e3 * T * mats[ps["mid2"]]["G"][2, 2] * np.eye(2)
            if ps["mid4"] and coupling:                         # Nastran: eps(z) = eps0 - z kappa_N
                Bc = -T * T * mat(ps["mid4"], "MID4")["G"]
            rho = mat(ps["mid1"] or ps["mid2"], "MID1/MID2")["rho"] if (ps["mid1"] or ps["mid2"] > 0) else 0.0
            sec = dict(kind="PSHELL", T=T, A=A, D=D, S=S, Bc=Bc, m=rho * T + ps["nsm"], rho=rho, nsm=ps["nsm"])
        elif pid in deck.pcomp:
            pc = deck.pcomp[pid]
            if pc["lam"] not in ("", "SYM"):
                raise NastranCardError(f"{where}: {pc['card']} {pid} LAM {pc['lam']} is not supported (blank or SYM)")
            plies = pc["plies"] + (pc["plies"][::-1] if pc["lam"] == "SYM" else [])
            pl = []
            for mid, t, th in plies:
                m = mat(mid, "ply")
                pl.append((m["G"], m["Gs"], t, m["rho"], th))
            A, Bl, D, S, m, T = laminate_abd(pl, pc["z0"], laminate_shear=laminate_shear)
            Bc = Bl if (coupling and np.abs(Bl).max() > 1e-12 * np.abs(A).max() * T) else None
            sec = dict(kind=pc["card"], T=T, A=A, D=D, S=S, Bc=Bc, m=m + pc["nsm"], rho=None, nsm=pc["nsm"])
            z = np.r_[0.0, np.cumsum([p[2] for p in pl])] + (-0.5 * T if pc["z0"] is None else float(pc["z0"]))
            sec["layers"] = [(p[0], z[j], z[j + 1], np.radians(p[4])) for j, p in enumerate(pl)]   # flaap.stress
        else:
            raise NastranCardError(f"{where}: property {pid} is not a PSHELL / PCOMP / PCOMPG")
        sections[pid] = sec
        return sec

    thick_tri = [0, 0.0]
    mcid_normal: dict = {}
    for kind, nn in (("quad", 4), ("tri", 3)):
        els = deck.shells[kind]
        if not els:
            continue
        pids = np.array([e[1] for e in els])
        conn = np.array([[lut[g] for g in e[2]] for e in els])
        theta = np.radians([e[3] for e in els])
        mcid = [e[4] for e in els]
        for s in range(0, len(els), chunk):
            sl = slice(s, s + chunk)
            Xe = X[conn[sl]]
            R, _ = local_frames(Xe)
            ne = Xe.shape[0]
            th = theta[sl].copy()
            for j, m in enumerate(mcid[sl]):
                if m is not None:
                    if m not in deck.frames:
                        raise NastranCardError(f"element {els[s + j][0]}: MCID {m} is not defined")
                    a = deck.frames[m].R[0]
                    a = a - (a @ R[j, 2]) * R[j, 2]
                    if np.linalg.norm(a) < 1e-6:     # projection undefined: element x axis (THETA 0), warned below
                        mcid_normal.setdefault(m, []).append(els[s + j][0])
                        continue
                    th[j] = np.arctan2(a @ R[j, 1], a @ R[j, 0])
            t = np.empty(ne)
            A = np.zeros((ne, 3, 3)); D = np.zeros((ne, 3, 3)); S = np.zeros((ne, 2, 2))
            Bc = np.zeros((ne, 3, 3)); mA = np.empty(ne)
            zo = np.zeros(ne)
            tn, mn = None, None
            has_b = False
            for j, p in enumerate(pids[sl]):
                e = els[s + j]
                where = f"{'CQUAD4' if nn == 4 else 'CTRIA3'} {e[0]}"
                sec = section(int(p), where)
                t[j] = sec["T"]
                A[j], D[j], S[j] = sec["A"], sec["D"], sec["S"]
                if sec["Bc"] is not None:
                    Bc[j] = sec["Bc"]
                    has_b = True
                mA[j] = sec["m"]
                zo[j] = e[5]
                if e[7] is not None:                              # corner thicknesses T1..Tn
                    if sec["kind"] != "PSHELL":
                        raise NastranCardError(f"{where}: corner thicknesses with a {sec['kind']} are not supported")
                    if e[5] != 0.0:
                        raise NastranCardError(f"{where}: ZOFFS together with corner thicknesses is not supported")
                    if tn is None:
                        tn = np.full((ne, nn), np.nan)
                    tc = np.array([sec["T"] if x is None else (x * sec["T"] if e[6] == 1 else x) for x in e[7]])
                    tn[j] = tc
                    mn = np.full((ne, nn), np.nan) if mn is None else mn
                    mn[j] = sec["rho"] * tc + sec["nsm"]
            A, D, Bc = _rot3(A, th), _rot3(D, th), _rot3(Bc, th)
            S = _rot2(S, th)
            sec0 = (A, D, Bc)
            if kind == "tri":       # DKT has no transverse shear: flag triangles whose shear flexibility matters
                area = 0.5 * np.linalg.norm(np.cross(Xe[:, 1] - Xe[:, 0], Xe[:, 2] - Xe[:, 0]), axis=1)
                qs = np.linalg.eigvalsh(D)[:, -1] / (np.maximum(np.linalg.eigvalsh(S)[:, 0], 1e-300) * area)
                thick_tri[0] += int((qs > 0.1).sum())
                thick_tri[1] = max(thick_tri[1], float(qs.max()))
            if np.any(zo != 0.0):                                # reference plane offset along the normal
                z = zo[:, None, None]
                D = D + 2 * z * Bc + z * z * A
                Bc = Bc + z * A
                has_b = True
            if tn is not None:                                   # elements without corners: nominal T
                nan = np.isnan(tn[:, 0])
                tn[nan] = t[nan, None]
                mn[nan] = mA[nan, None]
                if corner_thickness == "mean" and kind == "quad":    # constant element thickness = mean of Ti
                    tm = tn.mean(axis=1)
                    fac = tm / t
                    A = A * fac[:, None, None]
                    D = D * (fac ** 3)[:, None, None]
                    S = S * fac[:, None, None]
                    mA = mn.mean(axis=1)
                    t = tm
                    tn = None                    # stiffness: constant mean thickness; mass: follows the corners (mn)
                else:
                    fac = tn.mean(axis=1) / t
                Bc = Bc * (fac ** 2)[:, None, None]
                sec0 = tuple(a * (fac ** n)[:, None, None] for a, n in zip(sec0, (1, 3, 2)))   # ZOFFS is 0 here
            if has_b and not coupling:
                has_b = False
            if kind == "quad":
                Ke, Me, _ = section_quad_matrices(Xe, t, A, D, S, Bc if has_b else None, mA, lumped, drill, rotary,
                                                  tn=tn, mass_nodal=mn)
            else:
                if tn is not None:                               # mean thickness of the triangle
                    tm = tn.mean(axis=1)
                    S = S * (tm / t)[:, None, None]
                    A = A * (tm / t)[:, None, None]
                    D = D * ((tm / t) ** 3)[:, None, None]
                    mA = mn.mean(axis=1)
                    t = tm
                Ke, Me, _ = section_tri_matrices(Xe, t, A, D, mA, lumped, drill, rotary,
                                                 Bc if has_b and np.abs(Bc).max() > 0.0 else None,
                                                 S=S if tri_shear else None)
            if stress:
                pp = [int(p) for p in pids[sl]]
                stress_data.append({
                    "kind": kind, "eid": np.array([e[0] for e in els[sl]]), "conn": conn[sl], "pid": np.array(pp),
                    "th": th, "T": t if tn is None else tn.mean(axis=1), "zo": zo, "A": sec0[0], "D": sec0[1],
                    "B": sec0[2] if coupling else None, "D_shear": D,
                    "S": (S * (tn.mean(axis=1) / t)[:, None, None] if kind == "quad" and tn is not None else S)
                    if tri_shear or kind == "quad" else None,
                    "bend": np.array([1.0 if p not in deck.pshell else
                                      (deck.pshell[p]["bend"] if deck.pshell[p]["mid2"] > 0 else 0.0) for p in pp])})
            dofs = (6 * conn[sl][:, :, None] + np.arange(6)[None, None, :]).reshape(ne, -1)
            if requested or recover_all:
                for j, element in enumerate(els[sl]):
                    if recover_all:
                        remember(element[0], dofs[j], Ke[j], Me[j])
                    if element[0] in requested:
                        recovery[element[0]] = (dofs[j].copy(), Ke[j].copy())
            nd = dofs.shape[1]
            r = np.repeat(dofs, nd, 1).ravel()
            c = np.tile(dofs, (1, nd)).ravel()
            rk.append(r), ck.append(c), vk.append(Ke.ravel())
            rm.append(r), cm.append(c), vm.append(Me.ravel())
            mass_parts["shell"] += float(np.einsum("eii->", Me[:, 2::6, 2::6]))
            for a in range(conn.shape[1]):                       # shells' own rotation blocks (drilling check)
                np.add.at(shell_rot, conn[sl][:, a], Ke[:, 6 * a + 3:6 * a + 6, 6 * a + 3:6 * a + 6])
            if kind == "tri":                                    # Allman vertex rotations are physical
                tri_node[conn[sl].ravel()] = True
    for m, eids in mcid_normal.items():
        _fwarn(f"MCID {m}: its x axis is normal to {_id_phrase('shell element', eids, 8)}, so "
               "its projection on the element gives no material direction; these elements use their own x axis "
               "(G1 -> G2, THETA 0) instead.  Nastran's handling of this case is not documented in the public "
               "references FLAAP was checked against; for a laminate (PCOMP) or orthotropic material give an MCID "
               "whose x axis lies in the element plane, or THETA", stacklevel=2)
    n_shell_m = len(vm)                                          # mass entries so far are the shells'
    if thick_tri[0] and not tri_shear:
        _fwarn(f"{thick_tri[0]} CTRIA3 are thick for their size (bending / shear stiffness ratio D/(S A) up to "
               f"{thick_tri[1]:.3g} > 0.1): tri_shear=False (plain DKT) ignores transverse shear and is too stiff "
               "there (+6 % frequency on a span/thickness 10 laminate strip, +24 % at 5); use the default "
               "tri_shear=True or CQUAD4", stacklevel=2)
    # ---------------------------------------------------------- bars / beams
    warned_i12 = set()
    for b in deck.bars:
        where = f"{b['card']} {b['eid']}"
        p = _bar_props(deck, b)
        m = _material_1d(deck, p["mid"], where)
        for pf in (b["pa"], b["pb"]):
            if pf and pf.strip() and (not _is_int(pf) or any(ch not in "0123456" for ch in pf.strip())):
                raise NastranCardError(f"{where}: pin flag {pf!r} not understood (digits 1-6)")
        ia, ib = lut[b["ga"]], lut[b["gb"]]
        orient = b["orient"] if any(b["orient"]) else deck.baror.get("orient", ["", "", ""])
        offt = (b["offt"] or deck.baror.get("offt", "") or "GGG").upper()
        if len(offt) != 3 or any(ch not in "BGO" for ch in offt):
            raise NastranCardError(f"{where}: OFFT {offt} not understood")
        oflag = b.get("oflag") or (deck.baror.get("oflag") if not b["offt"] else None)   # old F: 1 vector, 2 G0
        if oflag == 2 and (not _is_int(orient[0] or "x") or any(x and _f(x) for x in orient[1:])):
            raise NastranCardError(f"{where}: orientation flag F = 2 needs the grid G0 in X1 and X2, X3 blank")
        if oflag == 2 or (oflag != 1 and orient[0] and _is_int(orient[0]) and not orient[1] and not orient[2]):
            g0 = int(orient[0])
            if g0 not in deck.grids:
                raise NastranCardError(f"{where}: orientation grid G0 {g0} is not defined")
            v = deck.grids[g0] - X[ia]
        else:
            vx = np.array([_f(x) for x in orient])
            if not vx.any():
                raise NastranCardError(f"{where}: no orientation vector (X1-X3 / G0 blank and no BAROR)")
            v = lam(ia).T @ vx if offt[0] == "G" else vx
            if offt[0] == "O":
                raise NastranCardError(f"{where}: OFFT {offt}: orientation in the element frame is not possible")
        offs = []
        Lo = None
        for w, ch, i in ((b["wa"], offt[1], ia), (b["wb"], offt[2], ib)):
            if ch == "O" and np.any(w):
                if Lo is None:      # offset frame: x from GA to GB, y in the plane of x and v (OptiStruct CBAR)
                    Lo = _beam_frame(X[ia], X[ib], v)
                offs.append(Lo.T @ w)
            else:
                offs.append(lam(i).T @ w if ch == "G" else np.asarray(w, float))
        xa, xb = X[ia] + offs[0], X[ib] + offs[1]
        if p["I12"] or (p["card"] == "PBEAM" and any(s[1]["I12"] for s in p.get("stations", []))):
            if id(p) not in warned_i12:
                warned_i12.add(id(p))
                _fwarn(f"{where}: I12 != 0: section rotated to its principal axes with I12 = int y z dA in the "
                       "element (y, z) (sign convention assumed, not checked against Nastran); K1 / K2 ignored",
                       stacklevel=2)
        Ke, Me, mtot = bar_element(xa, xb, v, m["E"], m["Gm"], p, m["rho"], lumped, where,
                                   lumped_torsion=b["card"] == "CBEAM")
        if (b["pa"] and _int0(b["pa"])) or (b["pb"] and _int0(b["pb"])):
            Ke = pin_release(Ke, _beam_frame(xa, xb, v), b["pa"] if _int0(b["pa"] or "0") else "",
                             b["pb"] if _int0(b["pb"] or "0") else "", where)
        Sl = np.zeros((12, 12))
        Sl[:6, :6], Sl[6:, 6:] = _link(offs[0]), _link(offs[1])
        dofs = np.concatenate([6 * ia + np.arange(6), 6 * ib + np.arange(6)])
        add(dofs, Sl.T @ Ke @ Sl, Sl.T @ Me @ Sl, eid=b["eid"])
        if stress:                  # Ke Sl: forces at the offset ends xa, xb
            ends = [p["prop_at"](s) if "prop_at" in p else p for s in (0.0, 1.0)]
            pts = [None, None] if any(p.get("neutral", (0.0, 0.0))) else [_stress_points(p, s) for s in (0.0, 1.0)]
            stress_data.append({"kind": "bar", "eid": b["eid"], "conn": (ia, ib), "K": Ke @ Sl,
                                "axes": _beam_frame(xa, xb, v),
                                "cdef": p.get("points") is not None,
                                "section": [(q["A"], q["I1"], q["I2"], q.get("I12") or 0.0, c)
                                            for q, c in zip(ends, pts)]})
        part("bar", mtot)
    # ---------------------------------------------------------- rods
    for r in deck.rods:
        where = f"CROD/CONROD {r['eid']}"
        if "pid" in r:
            if r["pid"] not in deck.prod:
                raise NastranCardError(f"{where}: PROD {r['pid']} is not defined")
            pr = deck.prod[r["pid"]]
            mid, A, J, nsm = pr["mid"], pr["A"], pr["J"], pr["nsm"]
        else:
            mid, A, J, nsm = r["mid"], r["A"], r["J"], r["nsm"]
        m = _material_1d(deck, mid, where)
        ia, ib = lut[r["ga"]], lut[r["gb"]]
        ax = X[ib] - X[ia]
        Lr = float(np.linalg.norm(ax))
        if Lr <= 0:
            raise NastranCardError(f"{where}: zero length")
        e = ax / Lr
        Kr = np.zeros((12, 12))
        P = np.zeros((12, 12))
        P[np.ix_([0, 1, 2, 6, 7, 8], [0, 1, 2, 6, 7, 8])] = np.kron([[1, -1], [-1, 1]], np.outer(e, e))
        Kr += m["E"] * A / Lr * P
        Q = np.zeros((12, 12))
        Q[np.ix_([3, 4, 5, 9, 10, 11], [3, 4, 5, 9, 10, 11])] = np.kron([[1, -1], [-1, 1]], np.outer(e, e))
        Kr += m["Gm"] * J / Lr * Q
        mL = (m["rho"] * A + nsm) * Lr
        Mr = np.zeros((12, 12))
        blkm = (np.eye(2) / 2.0) if lumped else (np.array([[2.0, 1.0], [1.0, 2.0]]) / 6.0)
        Mr[np.ix_([0, 1, 2, 6, 7, 8], [0, 1, 2, 6, 7, 8])] = mL * np.kron(blkm, np.eye(3))
        add(np.concatenate([6 * ia + np.arange(6), 6 * ib + np.arange(6)]), Kr, Mr, eid=r["eid"])
        if stress:
            stress_data.append({"kind": "rod", "eid": r["eid"], "conn": (ia, ib), "EA": m["E"] * A, "A": A,
                                "GJ": m["Gm"] * J})
        part("rod", mL)
    # ---------------------------------------------------------- shear panels
    if deck.shear:
        groups = {}
        for eid, pid, grids in deck.shear:
            where = f"CSHEAR {eid}"
            if pid not in deck.pshear:
                raise NastranCardError(f"{where}: PSHEAR {pid} is not defined")
            ps = deck.pshear[pid]
            m = _material_1d(deck, ps["mid"], where)
            groups.setdefault(pid, []).append((eid, [lut[g] for g in grids]))
        for pid, conns in groups.items():
            ps = deck.pshear[pid]
            m = deck.mats[ps["mid"]]
            ids, rows = zip(*conns)
            ca = np.array(rows)
            if stress:
                stress_data.append({"kind": "shear", "eid": ids, "conn": ca, "G": m["Gm"], "t": ps["t"]})
            for s in range(0, len(ca), chunk):
                c = ca[s:s + chunk]
                Ke, Me, area = shear_panel_matrices(X[c], ps["t"], m["Gm"], m["rho"] * ps["t"] + ps["nsm"], lumped)
                dofs = (6 * c[:, :, None] + np.arange(6)[None, None, :]).reshape(len(c), -1)
                if recover_all:
                    for j in range(len(c)):
                        remember(ids[s+j], dofs[j], Ke[j], Me[j])
                r = np.repeat(dofs, 24, 1).ravel()
                cc = np.tile(dofs, (1, 24)).ravel()
                rk.append(r), ck.append(cc), vk.append(Ke.ravel())
                rm.append(r), cm.append(cc), vm.append(Me.ravel())
                part("shear", float(((m["rho"] * ps["t"] + ps["nsm"]) * area).sum()))
    # ---------------------------------------------------------- solids
    solid_conn = []
    if deck.solids:
        groups = {}
        g_warn = set()
        for card, eid, pid, grids in deck.solids:
            where = f"{card} {eid}"
            ps = deck.psolid.get(pid)
            if ps is None:
                raise NastranCardError(f"{where}: PSOLID {pid} is not defined")
            if ps["fctn"] not in ("", "SMECH"):
                raise NastranCardError(f"{where}: PSOLID {pid} FCTN {ps['fctn']} is not supported (SMECH)")
            mid = ps["mid"]
            mt = deck.mats.get(mid)
            if mt is None or mt["kind"] != "MAT1":
                raise NastranCardError(f"{where}: material {mid} ({deck.mat_card.get(mid, 'not defined')}): solids "
                                       "need a MAT1 (anisotropic MAT9 solids are not supported)")
            if mid not in g_warn and mt["E"] > 0 and abs(mt["Gm"] - mt["E"] / (2 * (1 + mt["nu"]))) > 0.01 * mt["Gm"]:
                g_warn.add(mid)
                _fwarn(f"{where}: MAT1 {mid}: G {mt['Gm']:.6g} differs from E / 2(1 + nu); solids use E and nu",
                       stacklevel=2)
            kind, order = order_solid(card, [lut[g] if g else -1 for g in grids], X, where)
            groups.setdefault((kind, mid), []).append((eid, order))
        for (kind, mid), conns in groups.items():
            mt = deck.mats[mid]
            ids, rows = zip(*conns)
            ca = np.array(rows)
            solid_conn.append(ca)
            if stress:
                stress_data.append({"kind": kind, "eid": ids, "conn": ca, "E": mt["E"], "nu": mt["nu"]})
            nn = ca.shape[1]
            for s in range(0, len(ca), chunk):
                c = ca[s:s + chunk]
                Ke, Me = solid_matrices(kind, X[c], mt["E"], mt["nu"], mt["rho"], lumped)
                dofs = (6 * c[:, :, None] + np.arange(3)[None, None, :]).reshape(len(c), -1)
                if recover_all:
                    for j in range(len(c)):
                        remember(ids[s+j], dofs[j], Ke[j], Me[j])
                r = np.repeat(dofs, 3 * nn, 1).ravel()
                cc = np.tile(dofs, (1, 3 * nn)).ravel()
                rk.append(r), ck.append(cc), vk.append(Ke.ravel())
                rm.append(r), cm.append(cc), vm.append(Me.ravel())
                part("solid", float(np.einsum("eij->", Me[:, 0::3, 0::3])))

    # ---------------------------------------------------------- scalar springs / masses
    def scalar_vec(g, c, where):
        if not 1 <= c <= 6:
            raise NastranCardError(f"{where}: component {c} of grid {g} (scalar points are not supported)")
        i = lut[g]
        a = np.zeros(6)
        a[(0 if c <= 3 else 3):(3 if c <= 3 else 6)] = lam(i)[(c - 1) % 3]
        return 6 * i + np.arange(6), a

    for kind, items, table in (("spring", deck.springs, deck.pelas), ("mass", deck.cmass, deck.pmass)):
        for s in items:
            where = f"{s['card']} {s['eid']}"
            if "pid" in s:
                if s["pid"] not in table:
                    raise NastranCardError(f"{where}: property {s['pid']} is not defined")
                val = table[s["pid"]]
            else:
                val = s["value"]
            parts_ = [scalar_vec(g, c, where) for g, c in ((s["g1"], s["c1"]), (s["g2"], s["c2"])) if g]
            if not parts_:
                raise NastranCardError(f"{where}: no grid")
            dofs = np.concatenate([p_[0] for p_ in parts_])
            av = np.concatenate([parts_[0][1]] + ([-parts_[1][1]] if len(parts_) > 1 else []))
            Kx = val * np.outer(av, av)
            add(dofs, Kx if kind == "spring" else None, Kx if kind == "mass" else None, eid=s["eid"])
            if kind == "mass":
                part("cmass", val)
    # ---------------------------------------------------------- GENEL (general element, stiffness only)
    for ge in deck.genel:
        where = f"GENEL {ge['eid']}"
        Kii, S = ge["K"], ge["S"]
        Ke = np.block([[Kii, -Kii @ S], [-S.T @ Kii, S.T @ Kii @ S]])
        parts_ = [scalar_vec(g, c, where) for g, c in ge["ui"] + ge["ud"]]
        dofs = np.concatenate([p_[0] for p_ in parts_])
        Ab = sla.block_diag(*[p_[1][:, None] for p_ in parts_])           # (6 p, p): component -> grid DOFs
        add(dofs, Ab @ Ke @ Ab.T, eid=ge["eid"])
    # ---------------------------------------------------------- CBUSH
    for b in deck.bush:
        where = f"CBUSH {b['eid']}"
        if b["ocid"] >= 0:
            raise NastranCardError(f"{where}: OCID >= 0 (spring offset frame) is not supported")
        if b["pid"] not in deck.pbush:
            raise NastranCardError(f"{where}: PBUSH {b['pid']} is not defined")
        kv = np.asarray(deck.pbush[b["pid"]], float)
        ia = lut[b["ga"]]
        ib = lut[b["gb"]] if b["gb"] else None
        if b["cid"] is not None:
            if b["cid"] not in deck.frames:
                raise NastranCardError(f"{where}: CID {b['cid']} is not defined")
            Re = deck.frames[b["cid"]].axes_at(X[ia])
        else:
            if ib is None or np.linalg.norm(X[ib] - X[ia]) < 1e-12 * max(1.0, float(np.abs(X).max())):
                raise NastranCardError(f"{where}: grounded or zero-length CBUSH needs a CID")
            ex = (X[ib] - X[ia]) / np.linalg.norm(X[ib] - X[ia])
            o = b["orient"]
            if o[0] and _is_int(o[0]) and not o[1] and not o[2]:
                v = deck.grids[int(o[0])] - X[ia]
            else:
                v = lam(ia).T @ np.array([_f(x) for x in o])
            vy = v - (v @ ex) * ex
            if np.linalg.norm(vy) < 1e-8 * max(np.linalg.norm(v), 1e-300):
                raise NastranCardError(f"{where}: orientation vector missing or parallel to GA-GB")
            ey = vy / np.linalg.norm(vy)
            Re = np.array([ex, ey, np.cross(ex, ey)])
        Kb6 = np.zeros((6, 6))
        Kb6[:3, :3] = Re.T @ np.diag(kv[:3]) @ Re
        Kb6[3:, 3:] = Re.T @ np.diag(kv[3:]) @ Re
        bv = deck.pbush_b.get(b["pid"])                              # PBUSH B: viscous, same frame as K
        Bb6 = None
        if bv is not None:
            bv = np.asarray(bv, float)
            Bb6 = np.zeros((6, 6))
            Bb6[:3, :3] = Re.T @ np.diag(bv[:3]) @ Re
            Bb6[3:, 3:] = Re.T @ np.diag(bv[3:]) @ Re
            damp_count["PBUSH B"] = damp_count.get("PBUSH B", 0) + 1
        if ib is None:
            add(6 * ia + np.arange(6), Kb6, eid=b["eid"])
            if Bb6 is not None:
                add_b(6 * ia + np.arange(6), Bb6)
        else:
            pnt = X[ia] + b["s"] * (X[ib] - X[ia])
            Cm = np.hstack([-_link(pnt - X[ia]), _link(pnt - X[ib])])
            add(np.concatenate([6 * ia + np.arange(6), 6 * ib + np.arange(6)]), Cm.T @ Kb6 @ Cm, eid=b["eid"])
            if Bb6 is not None:
                add_b(np.concatenate([6 * ia + np.arange(6), 6 * ib + np.arange(6)]), Cm.T @ Bb6 @ Cm)
    # ---------------------------------------------------------- viscous dampers (CDAMP1 / CDAMP2, CVISC)
    # Nastran: B of CDAMPi / CVISC / PBUSH B is a viscous damping matrix (force per unit velocity), assembled
    # like a CELAS / CROD stiffness; MSC SOL 145 PK takes its modal projection B_hh into (2-172)
    for s in deck.dampers:
        where = f"{s['card']} {s['eid']}"
        if "pid" in s:
            if s["pid"] not in deck.pdamp:
                raise NastranCardError(f"{where}: PDAMP {s['pid']} is not defined")
            val = deck.pdamp[s["pid"]]
        else:
            val = s["value"]
        terms = [(g, c) for g, c in ((s["g1"], s["c1"]), (s["g2"], s["c2"])) if g]
        off = [g for g, c in terms if not 1 <= c <= 6 or g not in lut]
        if off or not terms:
            damp_skip.append(f"{where} ({'grid ' + str(off[0]) + ': scalar point or not in the model' if off else 'no grid'})")
            continue
        parts_ = [scalar_vec(g, c, where) for g, c in terms]
        dofs = np.concatenate([p_[0] for p_ in parts_])
        av = np.concatenate([parts_[0][1]] + ([-parts_[1][1]] if len(parts_) > 1 else []))
        add_b(dofs, val * np.outer(av, av))
        damp_count[s["card"]] = damp_count.get(s["card"], 0) + 1
    for s in deck.visc:
        where = f"CVISC {s['eid']}"
        if s["pid"] not in deck.pvisc:
            raise NastranCardError(f"{where}: PVISC {s['pid']} is not defined")
        if s["ga"] not in lut or s["gb"] not in lut:
            damp_skip.append(f"{where} (a grid not in the model)")
            continue
        ia, ib = lut[s["ga"]], lut[s["gb"]]
        L = np.linalg.norm(X[ib] - X[ia])
        if L <= 1e-12 * max(1.0, float(np.abs(X).max())):
            raise NastranCardError(f"{where}: G1 and G2 coincide (MSC QRG CVISC remark 3: use CDAMP or CBUSH)")
        e = (X[ib] - X[ia]) / L
        ce, cr = deck.pvisc[s["pid"]]
        t = np.concatenate([e, np.zeros(3), -e, np.zeros(3)])            # extension rate along G1 -> G2
        r = np.concatenate([np.zeros(3), e, np.zeros(3), -e])            # twist rate about the axis
        add_b(np.concatenate([6 * ia + np.arange(6), 6 * ib + np.arange(6)]), ce * np.outer(t, t) + cr * np.outer(r, r))
        damp_count["CVISC"] = damp_count.get("CVISC", 0) + 1
    scal = {n: deck.skipped[n] for n in _SCALAR_DAMPERS if deck.skipped.get(n)}
    if scal or damp_skip:
        _fwarn(f"{os.path.basename(deck.path)}: dampers left out: "
               + "; ".join([f"{n} x{c} (scalar points only, not modelled)" for n, c in scal.items()] + damp_skip[:6])
               + (" ..." if len(damp_skip) > 6 else ""), stacklevel=2)
    # ---------------------------------------------------------- CONM2 / CONM1
    for c in deck.conm2:
        i = lut[c["g"]]
        if c["cid"] not in (0, -1) and c["cid"] not in deck.frames:
            raise NastranCardError(f"CONM2 {c['eid']}: CID {c['cid']} is not defined")
        Rf = np.eye(3) if c["cid"] in (0, -1) else (deck.frames[c["cid"]].R if deck.frames[c["cid"]].kind == "R"
                                                     else deck.frames[c["cid"]].axes_at(X[i]))
        x = (c["x"] - X[i]) if c["cid"] == -1 else Rf.T @ c["x"]
        J = Rf.T @ c["J"] @ Rf
        Mc = np.zeros((6, 6))
        Mc[:3, :3] = c["m"] * np.eye(3)
        Sx = _skew(x)
        Mc[:3, 3:] = -c["m"] * Sx                                      # u_mass = u + th x x = u - [x]th
        Mc[3:, :3] = c["m"] * Sx
        Mc[3:, 3:] = J - c["m"] * Sx @ Sx
        add(6 * i + np.arange(6), None, Mc, eid=c["eid"])
        mass_parts["conm2"] += c["m"]
    for c in deck.conm1:
        i = lut[c["g"]]
        if c["cid"] and c["cid"] not in deck.frames:
            raise NastranCardError(f"CONM1 {c['eid']}: CID {c['cid']} is not defined")
        Rf = np.eye(3) if not c["cid"] else deck.frames[c["cid"]].axes_at(X[i])
        Bf = _blk(Rf)
        add(6 * i + np.arange(6), None, Bf.T @ c["M"] @ Bf, eid=c["eid"])
        part("conm1", float(c["M"][2, 2]))
    if not vk:
        raise NastranCardError(f"{os.path.basename(deck.path)}: no element with stiffness")
    K = sp.coo_matrix((np.concatenate(vk), (np.concatenate(rk), np.concatenate(ck))), shape=(ndof, ndof)).tocsr()
    M = sp.coo_matrix((np.concatenate(vm), (np.concatenate(rm), np.concatenate(cm))) if vm else
                      (np.zeros(0), (np.zeros(0, int), np.zeros(0, int))), shape=(ndof, ndof)).tocsr()
    K = (0.5 * (K + K.T)).tocsr()
    M = (wtmass * 0.5 * (M + M.T)).tocsr()
    Bv = None
    if vb:                                                         # WTMASS scales mass only, not dampers
        Bv = sp.coo_matrix((np.concatenate(vb), (np.concatenate(rb), np.concatenate(cb))), shape=(ndof, ndof))
        Bv = (0.5 * (Bv + Bv.T)).tocsr()
    # ---------------------------------------------------------- constraints
    mpc_sid, mpc_how = _select_set("MPC", mpc, deck, deck.mpc, deck.mpcadd)
    G, ind, dep = _constraints(deck, lut, X, Lam, ndof, mpc_sid)
    if has_cd:                                                     # basic <- global (CD) components
        Bm = sp.block_diag([sp.csr_matrix(_blk(lam(i))).T for i in range(len(node_ids))], format="csr")
        T = (Bm @ G).tocsr()
    else:
        T = G
    sid, spc_how = _select_set("SPC", spc, deck, deck.spc, deck.spcadd)
    spc_d = []
    if sid is not None:
        for g, comps in _expand(deck.spc, deck.spcadd, int(sid), "SPC"):
            if g in lut:
                spc_d += [6 * lut[g] + c for c in comps]
    n_ps = 0
    for g, comps in deck.ps.items():
        if g in lut:
            spc_d += [6 * lut[g] + c for c in comps]
            n_ps += len(comps)
    spc_d = np.array(sorted(set(spc_d)), int)
    if np.isin(spc_d, dep).any():
        bad = spc_d[np.isin(spc_d, dep)][:5]
        raise NastranCardError("SPC / PS on a DOF that a rigid element or MPC makes dependent (grid, comp): "
                               f"{[(int(node_ids[k // 6]), int(k % 6 + 1)) for k in bad]}")
    enforced = sid is not None and any(deck.spc_val.get(s) for s in [sid] + deck.spcadd.get(sid, []))
    pos = -np.ones(ndof, int)
    pos[ind] = np.arange(ind.size)
    Kc = (T.T @ K @ T).tocsr()
    Kd = Kc.diagonal()
    keep = np.ones(ind.size, bool)
    keep[pos[spc_d]] = False
    nostiff = keep & (np.abs(Kd) <= 1e-12 * np.abs(Kd).max())
    rot_solid = np.zeros(ind.size, bool)            # rotations of grids that only solids (3 DOFs per grid) use
    solid_rot_nodes = np.zeros(0, int)
    if solid_conn:
        sn = np.zeros(len(node_ids), bool)
        for ca in solid_conn:
            sn[ca.ravel()] = True
        zrot = (np.abs(Kd) <= 1e-12 * np.abs(Kd).max()) & sn[ind // 6] & (ind % 6 >= 3)
        rot_solid = nostiff & zrot
        cnt = np.zeros(len(node_ids), int)
        np.add.at(cnt, ind[zrot] // 6, 1)
        solid_rot_nodes = np.where(cnt == 3)[0]
    n_auto = int((nostiff & ~rot_solid).sum())
    if n_auto:
        _fwarn(f"{n_auto} degrees of freedom of the deck have no stiffness and are held (AUTOSPC)", notice=True)
    keep &= ~nostiff
    drill_mass = []
    if n_shell_m < len(vm):                     # concentrated / non-shell mass about drilling-only shell normals
        Mn = sp.coo_matrix((np.concatenate(vm[n_shell_m:]), (np.concatenate(rm[n_shell_m:]),
                                                             np.concatenate(cm[n_shell_m:]))), shape=(ndof, ndof))
        Mn = (wtmass * 0.5 * (Mn + Mn.T)).tocsr()
        ok = keep.copy()
        ok[pos[spc_d]] = False
        ok &= ~tri_node[ind // 6]
        drill_mass = _drill_inertia(deck, lut, X, shell_rot, Kc, (T.T @ Mn @ T).tocsr(), pos, ok, lam)
    if drill_mass:
        lst = ", ".join(f"{g} ({In:.3g} kg m^2, <= {fe_:.3g} Hz)" for g, _, _, In, fe_ in drill_mass[:8])
        _fwarn(f"concentrated rotational inertia about the shell normal on {len(drill_mass)} grid(s) whose normal "
               f"rotation only has the fictitious drilling stiffness (drill = {drill:.3g} = 1e-6 K6ROT): grid "
               f"(inertia, drilling-mode frequency bound) {lst}{' ...' if len(drill_mass) > 8 else ''}.  The "
               "inertia is a CONM / CMASS on the grid, or a mass hung off it by a rigid arm (RBE2 / RBAR / MPC "
               "with the grid's rotations independent).  This gives a spurious low mode (and spurious flutter); "
               "MSC Nastran's K6ROT penalty has the same form.  Attach the mass through an RBE2 / RBE3 patch "
               "spanning several grids (or a beam / CBUSH with rotational stiffness), or drop the normal-axis "
               "inertia", stacklevel=2)
    info = {"loose_grids": sorted(loose), "wtmass": wtmass, "lumped": lumped, "coupling": coupling, "spc_set": sid, "spc_how": spc_how,
            "mpc_set": mpc_sid, "mpc_how": mpc_how, "n_ps": n_ps, "spc_enforced": bool(enforced),
            "n_dep": int(dep.size), "n_spc": int(spc_d.size), "n_free": int(keep.sum()),
            "n_autospc": n_auto, "n_solid_rot": int(rot_solid.sum()), "has_cd": has_cd,
            "solid_conn": solid_conn, "solid_rot_nodes": solid_rot_nodes, "removed": np.where(nostiff)[0],
            "laminate_shear": laminate_shear, "drill": float(drill), "k6rot": float(k6rot), "drill_mass": drill_mass,
            "mass_parts": {k: wtmass * v for k, v in mass_parts.items()}, "dampers": dict(damp_count)}
    if stress:
        info["sections"] = sections
    fe = NastranFE(deck, node_ids, X, K, M, T, spc_d, np.where(keep)[0], info, ind_dofs=ind, recovery=recovery,
                   element_matrices=element_matrices, stress_data=stress_data, B=Bv)
    if reduction == "guyan":
        set_guyan(fe)
    return fe


def nastran_fe_modal(path: str, nmodes: int = 10, **kw) -> ModalModel:
    """Normal modes of a Nastran deck solved by FLAAP's FE (see :func:`build_nastran_fe`)."""
    return build_nastran_fe(path, **kw).modes(nmodes)


def skipped_summary(deck: NastranDeck) -> str:
    """``"NAME xN, ..."`` of the cards that the FE model does not use (``none`` if all are used)."""
    items = dict(deck.skipped)
    for n, c in deck.unsupported.items():
        items[n] = items.get(n, 0) + c
    for cnt in deck.load_other.values():
        for n, c in cnt.items():
            items[n] = items.get(n, 0) + c
    return ", ".join(f"{n} x{c}" for n, c in sorted(items.items())) or "none"


def fe_modal_model(path: str, nmodes: int | None = None, length_scale: float = 1.0, mass_scale: float = 1.0,
                   rigid: bool = False, rigid_hz: float = 1e-2, log=None, unsupported: str = "error",
                   spc: int | None = None, corner_thickness: str = "mean", rigid_axes: int | None = None, recover_all=False,
                   laminate_shear="energy", stress=False, factors=None, dampers=True, reduction="none", grids=()):
    """Launcher entry (``structure nastran`` with a bulk / run deck): ``(ModalModel, NastranFE)``.

    ``dampers`` (launcher key ``nastran_dampers``, default include): the viscous dampers of the deck (CDAMP1 /
    CDAMP2, CVISC, PBUSH B) give the full modal matrix ``B_hh = Phi^T B Phi`` (:attr:`ModalModel.viscous`, in SI
    like the generalized masses), added to the diagonal modal damping of the ``damping`` key; False leaves them out.

    ``nmodes`` elastic modes (default: ``ND`` of the case control's EIGRL / EIGR, else 10).  The modal model
    holds the grids of the shells, bars, beams, rods, shear panels and solids (CONM2 / RBE3 reference grids off
    the structure would disturb the spline; all grids if there is no such element); a stick model (no shell,
    panel or solid) also gets the grids its RBE2 / RBAR arms carry (LE / TE grids, chains followed), which give
    the spline its chordwise extent.  In SI through ``length_scale`` / ``mass_scale``
    as :func:`flaap.io.nastran.read_f06_modal` (nodes and translations times ``length_scale``, generalized
    masses times ``mass_scale length_scale^2``).  Modes below ``rigid_hz`` (rigid-body modes of a free-free
    model, or a mechanism of a constrained one, with a warning) are dropped unless ``rigid``.  Fewer modes than
    ``nmodes`` give a warning and ``n_modes_returned`` (``info``).  ``rigid_axes``: the number of rigid-body
    freedoms the config declares (``rigid_body_axes``, a free-flying model whose SPCs only remove other DOFs,
    e.g. a symmetry plane): exactly that many modes below ``rigid_hz`` give a notice, not the mechanism warning."""
    say = log if log is not None else (lambda s: None)
    deck = path
    if factors:                                                # {"E:3": 1.05}: tuned properties (flaap.gvt)
        from ..gvt import apply_deck_factors
        deck = read_fe_deck(str(path))
        apply_deck_factors(deck, factors)
    fe = build_nastran_fe(deck, laminate_shear=laminate_shear, unsupported=unsupported, spc=spc, corner_thickness=corner_thickness,
                          recover_all=recover_all, stress=stress, reduction=reduction, grids=grids)
    d = fe.deck
    if nmodes is None:
        nmodes = int(d.eigrl.get(d.case.get("method"), 0) or 10)
    nmodes = int(nmodes)
    free_free = fe.spc_dofs.size == 0
    nrig = 6 if free_free else 0
    nfree = fe.n_mode_dofs
    k = min(nmodes + nrig, nfree)
    while True:
        mm = fe.modes(k, sigma=-1.0 if free_free else 0.0)
        f = mm.freq_hz
        low = f < rigid_hz
        if (~low).sum() >= nmodes or k >= nfree or mm.nmodes < k:
            break
        k = min(k + int(low.sum()) + 1, nfree)
    rig = np.where(low)[0]
    ela = np.where(~low)[0][:nmodes]
    if rig.size and not free_free and rigid_axes is not None and rig.size == int(rigid_axes):
        _fwarn(f"{os.path.basename(str(path))}: {rig.size} rigid-body modes (free-flying model, rigid_body_axes "
               f"declares {int(rigid_axes)}; below {rigid_hz} Hz)", notice=True, stacklevel=2)
    elif rig.size and not free_free and rigid:
        _fwarn(f"{os.path.basename(str(path))}: {rig.size} rigid-body mode(s) below {rigid_hz} Hz kept as the rigid "
               "modes of the free-flying model (rigid_modes true; set rigid_body_axes to declare how many are expected)",
               notice=True, stacklevel=2)
    elif rig.size and not free_free:
        _fwarn(f"{os.path.basename(str(path))}: the constrained model has {rig.size} mode(s) below {rigid_hz} Hz "
               "(a mechanism or insufficient constraints: check SPC / PS / rigid elements)"
               + ("" if rigid else "; they are omitted (rigid_modes false)"), stacklevel=2)
    if rig.size and not rigid:
        say(f"  nastran FE: WARNING {rig.size} rigid-body / zero-frequency modes are omitted (rigid_modes false)")
    keep = np.concatenate([rig, ela]) if rigid else ela
    fin, ndrop = int(fe.info.get("finite_modes", nfree)), int(fe.info.get("nonphysical_modes_dropped", 0))
    if ela.size < nmodes and fin < nfree:
        raise InputError(
            f"{_label('nmodes')}: at most {int(ela.size)} for this deck ({os.path.basename(str(path))}); "
            f"{nmodes} were asked for.",
            field_name="nmodes",
            hint=f"nmodes {int(ela.size)}   # {nfree - fin} of the {nfree} free DOFs carry no mass, so the model has only "
                 f"{fin} finite modes ({int(rig.size)} rigid-body, {int(ela.size)} elastic); the next solver modes are "
                 f"numerical (omega^2 about 1e15 and above). For more modes give the massless DOFs mass (CONM2, "
                 f"rotary inertia, PARAM COUPMASS).")
    if ndrop:
        _fwarn(f"{os.path.basename(str(path))}: {ndrop} numerical mode(s) above the finite spectrum (rank of the "
               f"mass matrix {fin} of {nfree} free DOFs, massless DOFs have no mode) were dropped", notice=True,
               stacklevel=2)
    if ela.size < nmodes:
        msg = (f"{os.path.basename(str(path))}: nmodes {nmodes} requested but the FE model has only {ela.size} "
               f"elastic modes (n_modes_returned = {ela.size}; {nfree} free DOFs, massless DOFs have no mode)")
        say(f"  nastran FE: WARNING {msg}")
        _fwarn(msg, stacklevel=2)
        note_mode_count(nmodes, int(ela.size))
    fe.info["n_modes_requested"], fe.info["n_modes_returned"] = nmodes, int(ela.size)
    # full elastic shapes (all grids, basic, deck units, unit generalized mass) by label: flaap.restrained
    # keys are the canonical labels "mode N" (the builder renames "modeN" to "mode N"); readers look a label up
    # through full_mode_key(), which ignores blanks and case
    fe.info["modes_full"] = {"mode " + str(int(i) + 1): mm.shapes[:, :, i].copy() for i in ela}
    fe.info["omega_full"] = {"mode " + str(int(i) + 1): float(mm.omega[i]) for i in ela}
    fe.info["skipped_cards"] = skipped_summary(d)
    struct = {g for kind in ("quad", "tri") for e in d.shells[kind] for g in e[2]}
    struct |= {g for b in d.bars + d.rods for g in (b["ga"], b["gb"])}
    struct |= {g for e in d.solids for g in e[3] if g}
    struct |= {g for e in d.shear for g in e[2]}
    if struct and not (d.shells["quad"] or d.shells["tri"] or d.solids or d.shear):
        # stick model: the rigid arms (RBE2 / RBAR) hanging off the beam grids (leading / trailing-edge grids,
        # the grids a Nastran SPLINE would use) move rigidly with them and give the spline its chordwise extent
        arms = [(gn, gms) for _, gn, _, gms in d.rbe2] + [(r[1], [r[2]]) for r in d.rbar] + \
               [(r[2], [r[1]]) for r in d.rbar]
        grow = True
        while grow:
            new = {int(g) for gn, gms in arms if gn in struct for g in gms} - struct
            struct |= new
            grow = bool(new)
    if not struct:
        struct = set(int(g) for g in fe.node_ids) - set(fe.info["loose_grids"])
    # grids that a key or an aero-deck spline names (an RBE3 reference grid, a CONM2 grid, a fixed grid without an
    # element): in the modal model, but left out of the splines that choose their nodes themselves
    named = {int(g) for g in grids if int(g) in set(int(i) for i in fe.node_ids)} - struct
    fe.info["named_grids"] = sorted(named)
    struct = sorted(struct | named)
    rows = np.searchsorted(fe.node_ids, struct)
    sh = mm.shapes[rows][:, :, keep].copy()
    sh[:, :3, :] *= length_scale
    om = mm.omega[keep].copy()
    if rigid:
        om[:rig.size] = 0.0
    vis = fe.modal_damping(mm.shapes[:, :, keep]) if dampers else None
    if vis is not None:                          # generalized like the masses: deck -> SI by mass_scale length_scale^2
        vis = vis * (mass_scale * length_scale ** 2)
        fe.info["modal_viscous"] = vis
    out = ModalModel(fe.nodes[rows] * length_scale, sh, om, mm.gen_mass[keep] * mass_scale * length_scale ** 2,
                     name="nastran_fe", node_ids=fe.node_ids[rows].copy(),
                     labels=[("rigid" if i in rig else "mode") + str(int(i) + 1) for i in keep], viscous=vis)
    pos = {int(g): r for r, g in enumerate(struct)}
    out.elements = {}
    for kind, key in (("quad", "quads"), ("tri", "tris")):
        els = d.shells[kind]
        if els:
            out.elements[key] = [[pos[g] for g in e[2]] for e in els]
            out.elements[key[:-1] + "_pid"] = [e[1] for e in els]
    edges = [[pos[b["ga"]], pos[b["gb"]]] for b in d.bars + d.rods]
    if edges:
        out.elements["edges"] = edges
    ms = fe.mass_summary()
    n1 = len(d.bars) + len(d.rods) + len(d.springs) + len(d.bush) + len(d.cmass) + len(d.conm1)
    say(f"  nastran FE: {len(d.shells['quad'])} quads, {len(d.shells['tri'])} trias, {len(d.conm2)} CONM2, "
        f"{len(d.rbe2)} RBE2, {len(d.rbe3)} RBE3"
        + (f", {len(d.solids)} solids" if d.solids else "") + (f", {len(d.shear)} CSHEAR" if d.shear else "")
        + (f", {len(d.bars)} bars/beams, {len(d.rods)} rods, {len(d.springs)} springs, {len(d.bush)} bushes, "
           f"{len(d.cmass) + len(d.conm1)} CMASS/CONM1, {len(d.rbar)} RBAR" if n1 or d.rbar else "")
        + f"; {fe.info['n_free']} free DOFs (SPC set {fe.info['spc_set']} [{fe.info['spc_how']}], "
          f"{fe.info['n_ps']} PS DOFs, MPC set {fe.info['mpc_set']})")
    if fe.info.get("reduction"):
        r = fe.info["reduction"]
        say(f"  nastran FE: modes from the analysis set of the ASET / OMIT cards (Guyan reduction): {r['n_aset']} DOFs "
            f"kept, {r['n_omit']} omitted"
            + (f"; {r['n_outside']} named DOFs are constrained, dependent or without stiffness" if r["n_outside"] else ""))
    others = ", ".join(f"{k} {v:.6g}" for k, v in ms.items() if np.ndim(v) == 0 and k != "mass")
    try:
        fe.info["gpwg_text"] = fe.gpwg_text()
        say("  nastran FE: " + fe.info["gpwg_text"])
    except ValueError as exc:                                  # PARAM,GRDPNT names a grid that is not there
        fe.info["gpwg_text"] = f"GPWG check not available: {exc}"
        say("  nastran FE: " + fe.info["gpwg_text"])
    say(f"  nastran FE: mass {ms['mass']:.6g} deck units ({others}), "
        f"CG {np.round(ms['cg'], 4).tolist()}; modes {', '.join(f'{x:.4g}' for x in out.freq_hz[:12])} Hz")
    if fe.info["skipped_cards"] != "none":
        say(f"  nastran FE: cards not used: {fe.info['skipped_cards']}")
    if fe.B is not None:
        cnt = ", ".join(f"{k} x{v}" for k, v in fe.info.get("dampers", {}).items())
        if vis is None:
            say(f"  nastran FE: dampers {cnt} NOT used (nastran_dampers ignore)")
        else:
            gm, w = out.gen_mass, out.omega
            z = np.where(w > 0, np.diag(vis) / np.maximum(2 * w * gm, 1e-300), 0.0)
            say(f"  nastran FE: dampers {cnt} -> modal viscous damping B_hh (full {vis.shape[0]}x{vis.shape[0]} "
                f"matrix, added to C; diagonal as zeta = B_ii / (2 w_i m_i): "
                f"{', '.join(f'{x:.4g}' for x in z[:12])}; largest off-diagonal / diagonal "
                f"{_offdiag_ratio(vis):.3g})")
    return out, fe


def _offdiag_ratio(B) -> float:
    """max |B_ij| / sqrt(B_ii B_jj) over i != j whose diagonals are not round-off (0 for a diagonal matrix)."""
    dg = np.abs(np.diag(B))
    d = np.sqrt(np.where(dg > 1e-9 * max(float(dg.max(initial=0.0)), 1e-300), dg, 0.0))
    den = np.outer(d, d)
    off = np.abs(B - np.diag(np.diag(B)))
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(den > 0, off / den, 0.0)
    return float(r.max()) if r.size else 0.0


def _large(name: str, *fields) -> str:
    """One large-field card (``NAME*`` + 4 x 16 columns per line, ``*`` continuation lines)."""
    def fmt(x):
        return f"{x:>16d}" if isinstance(x, (int, np.integer)) else f"{float(x):>16.9E}"
    out, row = [], []
    for k, x in enumerate(fields):
        row.append(fmt(x))
        if len(row) == 4 or k == len(fields) - 1:
            out.append((f"{name + '*':<8s}" if not out else "*       ") + "".join(row))
            row = []
    return "\n".join(out)


def write_force_cards(path, node_ids, forces, *, sid: int = 1, rel_tol: float = 1e-9, comments=(),
                      extra=()) -> int:
    """Write nodal loads as Nastran ``FORCE`` (and ``MOMENT``) cards of load set ``sid`` (large field, CID 0, so
    the components are in the basic frame), for an ``INCLUDE`` in the bulk data.

    ``forces``: (Nn, 3) or (Nn, 6) in the deck's units.  Components below ``rel_tol`` x the largest force (moment)
    magnitude are left out; a grid whose three components are all left out gets no card.  ``comments`` become
    ``$`` lines; ``extra``: further bulk lines appended (e.g. a ``GRAV`` / ``LOAD`` card).  Returns the number of
    cards."""
    F = np.asarray(forces, float)
    if F.ndim != 2 or F.shape[1] not in (3, 6):
        raise ValueError("forces must be (Nn, 3) or (Nn, 6)")
    ids = np.asarray(node_ids, int)
    if ids.shape[0] != F.shape[0]:
        raise ValueError(f"{ids.shape[0]} node ids for {F.shape[0]} force rows")
    L = [f"$ {c}" for c in comments]
    n = 0
    for name, blk in (("FORCE", (0, 3)), ("MOMENT", (3, 6)))[:F.shape[1] // 3]:
        sub = F[:, blk[0]:blk[1]].copy()
        sub[np.abs(sub) <= rel_tol * float(np.abs(sub).max(initial=0.0))] = 0.0
        for g, row in zip(ids, sub):
            if np.any(row):
                L.append(_large(name, int(sid), int(g), 0, 1.0, *row))
                n += 1
    L += list(extra)
    if hasattr(path, "write"):
        path.write("\n".join(L) + "\n")
        return n
    with open(path, "w", newline="\n") as fh:
        fh.write("\n".join(L) + "\n")
    return n

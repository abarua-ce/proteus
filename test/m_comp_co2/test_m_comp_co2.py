#!/usr/bin/env python
"""Regression tests for the compositional CO2-brine model (m_comp_co2).

All cases come from one deck pair, m_comp_co2_p.py / m_comp_co2_n.py, with the
case chosen through proteus's Context; see m_comp_co2_p.py for the physics.

================  ======  =======  ==========================================
test              STAB    top      what is checked
================  ======  =======  ==========================================
static            0       closed   exact steady state: p and z never move
hydrostatic       2       closed   p keeps the hydrostatic gradient, z stays
                                   put, CO2 and H2O conserved
segregation       2       closed   CO2 and H2O conserved, the free gas rises
open_top          0       open     p matches the hydrostatic profile
open_top_stab2    2       open     the same through the EV path, CO2
                                   conserved
open_top_flux     2       open     two-point open-boundary flux: at rest, z
                                   stays z0, both components balance with the
                                   boundary flux, the flux dies out
throughflow       2       open+    brine pushed up through the column: z ->
                          bottom   z_in, both components balance, outflow
                                   carries CO2 at the brine's composition
gas_vent          2       open     free gas leaves the column (part vents
                                   through the top, most dissolves into the
                                   undersaturated brine): both components
                                   balance, z >= 0
seal_holds      2       closed   per-rock closure on: the ESF holds the gas
                                   pool; interface S_g within the per-rock S_r
seal_leaks_...    2       closed   closure off: the same gas crosses the ESF
one_rock_...      2       closed   no rock interfaces: closure on == off
diffusion         2, 0    closed   Dm = 1e-6, no gravity: a dissolved-CO2 step
                                   follows the heat equation (exact series and
                                   the 1-D scheme); CO2 and H2O conserved
                                   (STAB 2 totals)
================  ======  =======  ==========================================

Every checked number, its tolerance and the reason for the tolerance are in
ONE file, m_comp_co2_expected.txt.  To regenerate its expected column::

    PROTEUS_SAVE_COMPARISON=1 python -m pytest test_m_comp_co2.py

Saving rewrites only the rows of the tests that ran, so ``-k segregation``
regenerates just those.  Inspect the diff before committing -- a regenerated
file silently blesses whatever the code does today.

The same cases run standalone under parun, e.g.

    parun m_comp_co2_p.py m_comp_co2_n.py -C "case='rock_column' per_rock_closure=False" \\
          -P '-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist'
"""

import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest
from petsc4py import PETSc

from proteus import Context, defaults
from proteus.iproteus import NumericalSolution, default_s, opts
from proteus.kernels import m_comp_co2


HERE = Path(__file__).resolve().parent
EXPECTED_FILE = HERE / "m_comp_co2_expected.txt"

P_MODULE = "m_comp_co2_p"
N_MODULE = "m_comp_co2_n"

SAVE_COMPARISON = os.environ.get("PROTEUS_SAVE_COMPARISON", "") not in (
    "", "0", "no", "false", "False",
)

# Deck constants (m_comp_co2_p.py).
P_ATM = 1.013e5      # pressure at the top of the column [Pa]
RHO_W_MASS = 998.0   # brine density of the rest cases' hydrostatic IC [kg/m^3]
G_MAG = 9.81         # gravity magnitude [m/s^2]
LY = 1.0             # rest-case column height [m]
Z0 = 1.0e-5          # initial z of the single-phase rest cases
Y_SEAL0, Y_SEAL1 = 0.10, 0.14   # rock_column ESF bottom and top [m]

# Direct LU, as in parun -P.  The decks' KSP default with linTolFac = 1e-3
# leaves an inexact Newton step: on open_top Newton stalls at |r| = 7.2e-8
# against nl_atol_res = 1e-8 and the run gives up at t = 2.9 s.
PETSC_OPTIONS = {
    "ksp_type": "preonly",
    "pc_type": "lu",
    "pc_factor_mat_solver_type": "superlu_dist",
}

# Unwrapped, so a test that runs two cases does not wrap the wrapper.
POST_STEP = m_comp_co2.Coefficients.postStep


def _load_case(context):
    """Load the physics/numerics decks under a Context string."""
    for module_name in (P_MODULE, N_MODULE):
        sys.modules.pop(module_name, None)

    saved_path = sys.path[:]
    # The decks call Context.Options at import, which reads this module global --
    # the same channel parun's -C writes (as in test/richards/test_richards.py).
    Context.contextOptionsString = context
    try:
        # load_physics appends the deck directory to sys.path and removes the
        # first occurrence afterwards, so the insert is repeated per loader call.
        sys.path.insert(0, str(HERE))
        physics = defaults.load_physics(P_MODULE, str(HERE))
        # The numerics deck does "from m_comp_co2_p import *"; publish the
        # physics just loaded so it reads back this case's objects.
        sys.modules[P_MODULE] = physics
        sys.path.insert(0, str(HERE))
        numerics = defaults.load_numerics(N_MODULE, str(HERE))
    finally:
        Context.contextOptionsString = None
        sys.path[:] = saved_path
        sys.modules.pop(P_MODULE, None)
    return physics, numerics


def _fields(archive, names=("p", "z")):
    """Node y, the archived frame indices, and {name: {frame: array}}."""
    with h5py.File(archive, "r") as f:
        y = f["nodesSpatial_Domain0"][:, 1]
        frames = sorted(int(k[len("p_t"):]) for k in f.keys()
                        if k.startswith("p_t") and k[len("p_t"):].isdigit())
        # main's archiver names a derived scalar "Sg_t3", 1.9.x "Sg0_t3".
        def key(name, i):
            k = "%s_t%d" % (name, i)
            return k if k in f else "%s_t%d" % (name.rstrip("0") or name, i)
        fields = {name: {i: f[key(name, i)][:] for i in frames}
                  for name in names}
    return y, frames, fields


def _run(context, output_dir, monkeypatch):
    """Run one case to its end time; return its archive and per-step totals.

    totals has one row per step on the STAB=2 path (empty on STAB=0):
    (t, CO2, H2O, CO2 at the step's old time level, dt, CO2 boundary inflow,
    CO2 boundary outflow, H2O boundary inflow, H2O boundary outflow, H2O at the
    old level), from the kernel's conserved nodal masses: CO2 = sum_i ML_i
    mLow_n_i, mLow_n_i = (lumped phi N)_i z_i; H2O = sum_i ML_i mLow_i.  The
    boundary fluxes come from model.boundary_flux_node (two-point open-boundary
    flux per node, positive into the domain): inflow = sum of the positive node
    values, outflow = sum of the negative ones; 0 where the kernel does not
    provide the array.
    """
    totals = []

    def recording_post_step(self, t, firstStep=False):
        result = POST_STEP(self, t, firstStep)
        model = self.model
        # mLow_n is allocated by the first residual evaluation, so the spin-up
        # call (before any solve) is skipped and step 1 is kept.
        if self.STABILIZATION_TYPE == 2 and getattr(model, "mLow_n", None) is not None:
            n = model.mLow_n.shape[0]
            bf = getattr(model, "boundary_flux_node", None)
            if bf is None:
                bf = np.zeros(2 * n)
            b_c, b_w = bf[:n], bf[n:2 * n]
            totals.append((t,
                           float(np.dot(model.ML, model.mLow_n)),
                           float(np.dot(model.ML, model.mLow)),
                           float(np.dot(model.ML, model.mn_n)),
                           float(model.timeIntegration.dt),
                           float(b_c[b_c > 0].sum()), float(b_c[b_c < 0].sum()),
                           float(b_w[b_w > 0].sum()), float(b_w[b_w < 0].sum()),
                           float(np.dot(model.ML, model.mn))))
        return result

    monkeypatch.setattr(m_comp_co2.Coefficients, "postStep", recording_post_step)
    monkeypatch.chdir(output_dir)
    physics, numerics = _load_case(context)

    system = defaults.System_base()
    system.name = physics.name
    system.sList = [default_s]
    # None: NumericalSolution builds the output times from the deck's T, nDTout.
    system.tnList = None

    opts.logLevel = 1
    opts.verbose = False
    opts.profile = False
    opts.gatherArchive = True

    petsc_options = PETSc.Options()
    for key, value in PETSC_OPTIONS.items():
        petsc_options.setValue(key, value)
    try:
        numerical_solution = NumericalSolution.NS_base(
            system, [physics], [numerics], system.sList, opts
        )
        numerical_solution.calculateSolution(system.name)
        del numerical_solution
    finally:
        for key in PETSC_OPTIONS:
            petsc_options.delValue(key)

    archive = None
    for candidate in (output_dir / (system.name + ".h5"),
                      output_dir / (system.name + "global.h5")):
        if candidate.exists():
            archive = candidate
    assert archive is not None, "{0}: no archive in {1}".format(context, output_dir)
    # calculateSolution returns normally when a step fails for good; the archive
    # then stops at the failure, so a missing frame means the run did not reach T.
    _, frames, _ = _fields(archive)
    assert len(frames) == numerics.nDTout + 1, (
        "{0}: archived {1} of {2} frames; the run stopped before T = {3:g} s"
        .format(context, len(frames), numerics.nDTout + 1, numerics.T))
    return archive, np.array(totals)


def _drifts(totals):
    """co2_drift and h2o_drift: max relative change of each total.

    CO2 starts from step 1's old level (the initial state); H2O has no old-level
    total, so it starts from the end of step 1.
    """
    assert len(totals) > 0, "no STAB=2 totals were recorded"
    co2_0, h2o_0 = totals[0, 3], totals[0, 2]
    return {
        "co2_drift": np.abs(totals[:, 1] - co2_0).max() / abs(co2_0),
        "h2o_drift": np.abs(totals[:, 2] - h2o_0).max() / abs(h2o_0),
    }


def _hydrostatic(y):
    return P_ATM + RHO_W_MASS * G_MAG * (LY - y)


def _read_expected():
    """{(case, metric): (expected, tolerance)} from m_comp_co2_expected.txt."""
    rows = {}
    for line in EXPECTED_FILE.read_text().splitlines():
        fields = line.split("#", 1)[0].split()
        if fields:
            case, metric, expected, tolerance = fields
            rows[(case, metric)] = (float(expected), float(tolerance))
    return rows


def _save_expected(case, metrics):
    """Rewrite the expected column of this case's rows; keep tolerances, notes."""
    lines = EXPECTED_FILE.read_text().splitlines(keepends=True)
    saved = set()
    for k, line in enumerate(lines):
        data, hash_, note = line.partition("#")
        fields = data.split()
        if fields and fields[0] == case and fields[1] in metrics:
            lines[k] = "{0:<24}{1:<19}{2:<14.6e}{3:<10}{4}{5}".format(
                fields[0], fields[1], metrics[fields[1]], fields[3], hash_,
                note if hash_ else "\n")
            saved.add(fields[1])
    missing = sorted(set(metrics) - saved)
    assert not missing, (
        "{0}: add rows (with a tolerance) to {1} for {2}".format(
            case, EXPECTED_FILE.name, missing))
    EXPECTED_FILE.write_text("".join(lines))


def _check(case, metrics):
    """Compare (or, with PROTEUS_SAVE_COMPARISON, save) this case's metrics."""
    if SAVE_COMPARISON:
        _save_expected(case, metrics)
        pytest.skip("wrote {0} values of {1}".format(len(metrics), EXPECTED_FILE.name))
    rows = _read_expected()
    for metric, value in metrics.items():
        assert (case, metric) in rows, (
            "{0} has no row {1} {2}".format(EXPECTED_FILE.name, case, metric))
        expected, tolerance = rows[(case, metric)]
        assert abs(value - expected) <= tolerance, (
            "{0} {1} = {2:.6e}, expected {3:.6e} +/- {4:.1e}".format(
                case, metric, value, expected, tolerance))


class TestRestAndConservation:

    def test_static(self, tmp_path, monkeypatch):
        archive, _ = _run("case='static'", tmp_path, monkeypatch)
        _, frames, f = _fields(archive)
        _check("static", {
            "p_dev": max(np.abs(f["p"][i] - P_ATM).max() for i in frames),
            "z_dev": max(np.abs(f["z"][i] - Z0).max() for i in frames),
        })

    def test_hydrostatic(self, tmp_path, monkeypatch):
        archive, totals = _run("case='hydrostatic'", tmp_path, monkeypatch)
        y, frames, f = _fields(archive)
        p_h = _hydrostatic(y)
        profile = [f["p"][i] - p_h for i in frames]
        metrics = {
            "p_profile_dev": max(np.abs(d - d.mean()).max() for d in profile),
            "z_dev": max(np.abs(f["z"][i] - Z0).max() for i in frames),
        }
        metrics.update(_drifts(totals))
        _check("hydrostatic", metrics)

    def test_segregation(self, tmp_path, monkeypatch):
        archive, totals = _run("case='segregation'", tmp_path, monkeypatch)
        y, frames, f = _fields(archive, ("p", "Sg0"))
        # Sg is archived from the first step on, so only the end is used.
        Sg = f["Sg0"][frames[-1]]
        metrics = {"gas_centroid": np.dot(Sg, y) / Sg.sum()}
        metrics.update(_drifts(totals))
        _check("segregation", metrics)

    def test_open_top(self, tmp_path, monkeypatch):
        archive, _ = _run("case='open_top'", tmp_path, monkeypatch)
        _check("open_top", self._open_top_metrics(archive))

    def test_open_top_stab2(self, tmp_path, monkeypatch):
        archive, totals = _run("case='open_top_stab2'", tmp_path, monkeypatch)
        metrics = self._open_top_metrics(archive)
        # Brine crosses the open top, so only CO2 is conserved.
        metrics["co2_drift"] = _drifts(totals)["co2_drift"]
        _check("open_top_stab2", metrics)

    @staticmethod
    def _open_top_metrics(archive):
        y, frames, f = _fields(archive)
        p_h = _hydrostatic(y)
        return {
            "p_dev": max(np.abs(f["p"][i] - p_h).max() for i in frames),
            "z_dev": max(np.abs(f["z"][i] - Z0).max() for i in frames),
        }


def _seal_holds_metrics(archive, totals):
    """rock_column with the per-rock closure: the ESF holds the pool."""
    y, frames, f = _fields(archive, ("p", "Sg0", "Sg_rock_min0", "Sg_rock_max0"))
    last = frames[-1]
    esf = (y > Y_SEAL0 + 1.0e-9) & (y < Y_SEAL1 - 1.0e-9)
    pool = (y > Y_SEAL0 - 0.02) & (y < Y_SEAL0 - 1.0e-9)
    iface = np.isclose(y, Y_SEAL0) | np.isclose(y, Y_SEAL1)
    lower = np.isclose(y, Y_SEAL0)
    # At an interface node the flash S_g is the pore-volume average of the
    # per-rock S_r, so it lies within [min_r S_r, max_r S_r].
    violation = 0.0
    for i in frames:
        Sg = f["Sg0"][i][iface]
        violation = max(violation,
                        np.max(f["Sg_rock_min0"][i][iface] - Sg),
                        np.max(Sg - f["Sg_rock_max0"][i][iface]))
    metrics = {
        "pool_Sg": f["Sg0"][last][pool].max(),
        "esf_Sg": f["Sg0"][last][esf].max(),
        "bracket_violation": max(violation, 0.0),
        "interface_jump": np.min(f["Sg_rock_max0"][last][lower]
                                 - f["Sg_rock_min0"][last][lower]),
    }
    metrics.update(_drifts(totals))
    return metrics


def _seal_leaks_metrics(archive, totals):
    """rock_column without the closure: gas crosses the ESF."""
    y, frames, f = _fields(archive, ("p", "Sg0"))
    metrics = {"above_Sg": f["Sg0"][frames[-1]][y > Y_SEAL1 + 1.0e-9].max()}
    metrics.update(_drifts(totals))
    return metrics


class TestPerRockClosure:

    def test_seal_holds(self, tmp_path, monkeypatch):
        archive, totals = _run(
            "case='rock_column' per_rock_closure=True one_rock=False T=600.0",
            tmp_path, monkeypatch)
        _check("rock_column", _seal_holds_metrics(archive, totals))

    def test_seal_leaks_without_closure(self, tmp_path, monkeypatch):
        archive, totals = _run(
            "case='rock_column' per_rock_closure=False one_rock=False T=600.0",
            tmp_path, monkeypatch)
        _check("rock_column_no_closure", _seal_leaks_metrics(archive, totals))

    def test_one_rock_unchanged(self, tmp_path, monkeypatch):
        runs = {}
        for closure in (True, False):
            output_dir = tmp_path / str(closure)
            output_dir.mkdir()
            archive, _ = _run(
                "case='rock_column' per_rock_closure={0} one_rock=True T=300.0"
                .format(closure), output_dir, monkeypatch)
            runs[closure] = _fields(archive)
        _, frames, on = runs[True]
        _, _, off = runs[False]
        # No node is shared by two rocks, so the closure must change nothing.
        _check("rock_column_one_rock", {
            "p_diff": max(np.abs(on["p"][i] - off["p"][i]).max() for i in frames),
            "z_diff": max(np.abs(on["z"][i] - off["z"][i]).max() for i in frames),
        })


def _balances(totals):
    """Per-step imbalance of each component against its boundary fluxes.

    For a converged step, storage change = dt * (boundary inflow + outflow),
    because the interior fluxes cancel edge by edge.  Returned relative to the
    component's total so the tolerance reads as a fraction of the inventory.
    """
    assert len(totals) > 0, "no STAB=2 totals were recorded"
    t, co2, h2o, co2_old, dt, bc_in, bc_out, bw_in, bw_out, h2o_old = totals.T
    co2_err = np.abs((co2 - co2_old) - dt * (bc_in + bc_out)) / np.abs(co2).max()
    # H2O has no old-level total before step 1's storage is written, so step 1
    # is excluded (as in _drifts).
    h2o_err = np.abs((h2o - h2o_old) - dt * (bw_in + bw_out))[1:] / np.abs(h2o).max()
    return {"co2_balance": co2_err.max(), "h2o_balance": h2o_err.max()}


class TestOpenBoundary:
    """Two-point open-boundary flux (numericalFluxType = m_comp_co2.NumericalFlux)
    on p-Dirichlet faces, open CO2 faces given by getDBC_z / 'outFlow';
    design in proteus/m_comp_co2/OPEN_TOP_BOUNDARY.md."""

    def test_open_top_flux(self, tmp_path, monkeypatch):
        archive, totals = _run("case='open_top_flux'", tmp_path, monkeypatch)
        y, frames, f = _fields(archive)
        p_h = _hydrostatic(y)
        h2o = totals[:, 2]
        bw_last = abs(totals[-1, 7] + totals[-1, 8])
        metrics = {
            "p_dev": max(np.abs(f["p"][i] - p_h).max() for i in frames),
            "z_dev": max(np.abs(f["z"][i] - Z0).max() for i in frames),
            # the column settles: the last step's H2O boundary flux over the
            # whole run is a negligible fraction of the H2O inventory
            "rest_flux": bw_last * totals[-1, 0] / np.abs(h2o).max(),
        }
        metrics.update(_balances(totals))
        _check("open_top_flux", metrics)

    def test_throughflow(self, tmp_path, monkeypatch):
        archive, totals = _run("case='throughflow'", tmp_path, monkeypatch)
        y, frames, f = _fields(archive)
        z_in = 2.0e-5                                   # = m_comp_co2_p.Z_IN
        bc_in, bc_out, bw_in, bw_out = totals[-1, 5:9]
        metrics = {
            # ~6.7 pore volumes flushed: the column holds the inflowing brine
            "z_end_dev": np.abs(f["z"][frames[-1]] - z_in).max() / z_in,
            # steady state: CO2 in = CO2 out ...
            "co2_steady": abs(bc_in + bc_out) / bc_in,
            # ... and the outflow carries CO2 at the composition of the inflowing
            # brine (brine carries its dissolved fraction X, which the flash
            # gives as X = z exactly in undersaturated brine).
            "outflow_x": abs((bc_out / (bc_out + bw_out)) / (bc_in / (bc_in + bw_in)) - 1.0),
        }
        metrics.update(_balances(totals))
        _check("throughflow", metrics)

    def test_gas_vent(self, tmp_path, monkeypatch):
        archive, totals = _run("case='gas_vent'", tmp_path, monkeypatch)
        y, frames, f = _fields(archive, ("p", "z", "Sg0"))
        sg0 = f["Sg0"][frames[0]].sum()
        metrics = {
            "z_min": min(0.0, min(f["z"][i].min() for i in frames)),
            # free gas left at the end, as a fraction of the initial free gas
            "gas_left": f["Sg0"][frames[-1]].sum() / sg0,
            # CO2 that left through the top, over the initial inventory.  Not the
            # inventory change: the brine (z = 6e-4) is below X_eq at depth, so
            # most of the gas dissolves, and saturated brine drawn in at the top
            # to replace its volume brings in more CO2 than vents (+4% net).
            "co2_vented": -(totals[:, 4] * totals[:, 6]).sum() / totals[0, 3],
        }
        metrics.update(_balances(totals))
        _check("gas_vent", metrics)


# FCT test constants (m_comp_co2_p.py / m_comp_co2_n.py: front, slug).
Z_IN = 2.0e-5               # front: z of the inflowing brine
Z_SLUG = 2.0e-4             # slug: z inside the square
V_PORE = 1.0e-5 / 0.30      # pore velocity of front (y) and slug (x and y) [m/s]
T_FRONT, T_SLUG = 1.5e4, 4.5e3
SLUG_BOX = (0.05, 0.15)


def _subdir(tmp_path, name):
    """A fresh directory for one of a test's runs (_run changes into it)."""
    d = tmp_path / name
    d.mkdir()
    return d


def _mesh(archive):
    """Node coordinates (x, y) and the triangles of the archive."""
    with h5py.File(archive, "r") as f:
        return f["nodesSpatial_Domain0"][:, :2], f["elementsSpatial_Domain0"][:]


def _node_area(x, elems):
    """Lumped area of each node (a third of each incident triangle)."""
    X = x[elems]
    a = 0.5 * np.abs((X[:, 1, 0] - X[:, 0, 0]) * (X[:, 2, 1] - X[:, 0, 1])
                     - (X[:, 2, 0] - X[:, 0, 0]) * (X[:, 1, 1] - X[:, 0, 1]))
    w = np.zeros(x.shape[0])
    for k in range(3):
        np.add.at(w, elems[:, k], a / 3.0)
    return w


def _fct_metrics(archive, totals, case):
    """Sharpness, bounds and balances of a front or slug run at its end time.

    l1: lumped-area L1 error of z against the exact solution (the step at
    y = V t, the square moved by V t in x and in y), per jump and per the
    column area (front) or the square's area (slug).  peak: max (z - z0) per
    jump at the end.  bound_excess: max over frames of how far z leaves
    [z0, z_in / z_slug], per jump.
    """
    x, elems = _mesh(archive)
    _, frames, f = _fields(archive)
    z = f["z"][frames[-1]]
    w = _node_area(x, elems)
    if case == "front":
        ze = np.where(x[:, 1] < V_PORE * T_FRONT, Z_IN, Z0)
        hi, norm = Z_IN, 0.1 * LY
    else:
        a, b = (c + V_PORE * T_SLUG for c in SLUG_BOX)
        inside = (x[:, 0] >= a) & (x[:, 0] <= b) & (x[:, 1] >= a) & (x[:, 1] <= b)
        ze = np.where(inside, Z_SLUG, Z0)
        hi, norm = Z_SLUG, (SLUG_BOX[1] - SLUG_BOX[0]) ** 2
    jump = hi - Z0
    metrics = {
        "l1": (w * np.abs(z - ze)).sum() / (jump * norm),
        "peak": (z.max() - Z0) / jump,
        "bound_excess": max(max(f["z"][i].max() - hi, Z0 - f["z"][i].min(), 0.0)
                            for i in frames) / jump,
    }
    metrics.update(_balances(totals))
    return metrics


class TestFCT:
    """Composition FCT (FCT=True, cE = 0; proteus/m_comp_co2/FCT_COMPOSITION.md):
    antidiffusion of the dissolved CO2 between single-phase brine nodes, limited
    on the composition, through the proteus FCT hook in Newton.solve."""

    def test_fct_compatible(self, tmp_path, monkeypatch):
        # uniform z: the antidiffusive flux vanishes, FCT on = FCT off (round-off:
        # the flash's X offset depends weakly on p)
        off, _ = _run("case='hydrostatic' cE=0.0", _subdir(tmp_path, "off"), monkeypatch)
        on, totals = _run("case='hydrostatic' fct=True", _subdir(tmp_path, "on"), monkeypatch)
        _, frames, f0 = _fields(off)
        _, _, f1 = _fields(on)
        metrics = {"z_vs_off": max(np.abs(f1["z"][i] - f0["z"][i]).max() for i in frames)}
        metrics.update(_balances(totals))
        _check("fct_compatible", metrics)

    def test_fct_two_phase(self, tmp_path, monkeypatch):
        # free gas everywhere near the band: no correction on edges touching a
        # two-phase node, so FCT on = FCT off
        off, _ = _run("case='segregation' cE=0.0", _subdir(tmp_path, "off"), monkeypatch)
        on, totals = _run("case='segregation' fct=True", _subdir(tmp_path, "on"), monkeypatch)
        _, frames, f0 = _fields(off)
        _, _, f1 = _fields(on)
        metrics = {"z_vs_off": max(np.abs(f1["z"][i] - f0["z"][i]).max() for i in frames)}
        metrics.update(_balances(totals))
        _check("fct_two_phase", metrics)

    def _sharpness(self, case, context_fct, context_up, tmp_path, monkeypatch):
        up, totals_up = _run(context_up, _subdir(tmp_path, "up"), monkeypatch)
        on, totals = _run(context_fct, _subdir(tmp_path, "fct"), monkeypatch)
        metrics = _fct_metrics(on, totals, case)
        metrics["l1_ratio"] = metrics["l1"] / _fct_metrics(up, totals_up, case)["l1"]
        return metrics

    def test_fct_front(self, tmp_path, monkeypatch):
        _check("fct_front", self._sharpness(
            "front", "case='front' fct=True", "case='front' cE=0.0", tmp_path, monkeypatch))

    def test_fct_slug(self, tmp_path, monkeypatch):
        _check("fct_slug", self._sharpness(
            "slug", "case='slug' fct=True", "case='slug' cE=0.0", tmp_path, monkeypatch))

    def test_fct_slug_implicit(self, tmp_path, monkeypatch):
        on, totals = _run("case='slug' fct=True fct_type='implicit'", tmp_path, monkeypatch)
        _check("fct_slug_implicit", _fct_metrics(on, totals, "slug"))

    def test_fct_slug_monolithic(self, tmp_path, monkeypatch):
        # monolithic convex limiting: the limited flux in the residual, one Newton
        # solve, bounds of the current iterate; they hold at the converged solution
        on, totals = _run("case='slug' fct=True fct_type='monolithic'", tmp_path, monkeypatch)
        _check("fct_slug_monolithic", _fct_metrics(on, totals, "slug"))

    def test_fct_slug_monolithic_lagged(self, tmp_path, monkeypatch):
        # the same with the bounds of t^n (constant in the step, exact Jacobian)
        on, totals = _run("case='slug' fct=True fct_type='monolithic-lagged'", tmp_path, monkeypatch)
        _check("fct_slug_monolithic_lagged", _fct_metrics(on, totals, "slug"))

    def test_fct_slug_unstructured(self, tmp_path, monkeypatch):
        _check("fct_slug_unstructured", self._sharpness(
            "slug", "case='slug' fct=True mesh='unstructured'",
            "case='slug' cE=0.0 mesh='unstructured'", tmp_path, monkeypatch))


class TestFCTPerRock:
    """FCT at rock interfaces (per-rock closure, C sand / ESF / C sand strip)."""

    def test_fct_seal_holds(self, tmp_path, monkeypatch):
        # the existing per-rock leak test with FCT on: the same rows must hold
        archive, totals = _run(
            "case='rock_column' per_rock_closure=True one_rock=False T=600.0 fct=True",
            tmp_path, monkeypatch)
        _check("rock_column", _seal_holds_metrics(archive, totals))
        _, frames, f = _fields(archive)
        _check("fct_rock_column", {"z_min": min(0.0, min(f["z"][i].min() for i in frames))})

    def test_fct_seal_leaks_without_closure(self, tmp_path, monkeypatch):
        archive, totals = _run(
            "case='rock_column' per_rock_closure=False one_rock=False T=600.0 fct=True",
            tmp_path, monkeypatch)
        _check("rock_column_no_closure", _seal_leaks_metrics(archive, totals))

    def test_fct_rock_front(self, tmp_path, monkeypatch):
        # dissolved CO2 pushed through the C/ESF interface in single-phase brine:
        # FCT acts at the multi-rock nodes (per-rock edge slots and closure)
        runs = {}
        for name, ctx in (("up", "case='rock_front'"), ("fct", "case='rock_front' fct=True")):
            archive, totals = _run(ctx, _subdir(tmp_path, name), monkeypatch)
            runs[name] = _rock_front_metrics(archive, totals)
        metrics = dict(runs["fct"])
        metrics["l1_ratio"] = runs["fct"]["l1"] / runs["up"]["l1"]
        _check("fct_rock_front", metrics)


DM_DIFFUSION, Z_HI_DIFFUSION = 1.0e-6, 2.0e-4   # diffusion (m_comp_co2_p.py)


def _diffusion_exact(y, t, nterms=400):
    """Closed column [0, LY], z = Z_HI below LY/2 and Z0 above at t = 0, under
    dz/dt = Dm d2z/dy2 with no-flux ends:
      z = zbar + sum_n 2 dz sin(n pi/2)/(n pi) cos(n pi y/LY) exp(-(n pi/LY)^2 Dm t)."""
    jump = Z_HI_DIFFUSION - Z0
    z = np.full_like(y, 0.5 * (Z_HI_DIFFUSION + Z0))
    for n in range(1, nterms + 1):
        k = n * np.pi / LY
        z += 2.0 * jump * np.sin(0.5 * n * np.pi) / (n * np.pi) \
            * np.cos(k * y) * np.exp(-k * k * DM_DIFFUSION * t)
    return z


def _diffusion_scheme(y_nodes, dt, nsteps):
    """The kernel's discretization of the same problem in 1-D: P1 on the node
    rows, lumped mass, backward Euler, no-flux ends (natural boundary)."""
    h = y_nodes[1] - y_nodes[0]
    n = y_nodes.shape[0]
    z = np.where(y_nodes < 0.5 * LY, Z_HI_DIFFUSION, Z0)
    z[np.isclose(y_nodes, 0.5 * LY)] = 0.5 * (Z_HI_DIFFUSION + Z0)
    ml = np.full(n, h)
    ml[0] = ml[-1] = 0.5 * h
    stiff = (np.diag(np.r_[1.0, np.full(n - 2, 2.0), 1.0]) - np.diag(np.ones(n - 1), 1)
             - np.diag(np.ones(n - 1), -1)) / h
    a = np.diag(ml / dt) + DM_DIFFUSION * stiff
    for _ in range(nsteps):
        z = np.linalg.solve(a, ml / dt * z)
    return z


T_DIFFUSION, DT_DIFFUSION = 2.0e4, 2.0e2   # diffusion (m_comp_co2_n.py): dt = T / nDTout


class TestDiffusion:
    """Aqueous molecular diffusion (Coefficients Dm) on the edge-graph (STAB 2) and
    Galerkin (STAB 0) paths."""

    @pytest.mark.parametrize("stab", [2, 0])
    def test_diffusion(self, stab, tmp_path, monkeypatch):
        # Single-phase brine at rest: X = z and S_a = 1, so the CO2 balance is
        # d(phi rho_a z)/dt = div(phi rho_a Dm grad z), the heat equation up to
        # the 2e-4 relative change of rho_a with X.  On this mesh with vertex
        # quadrature both paths reduce to the same lumped-P1 scheme.
        archive, totals = _run("case='diffusion' stab={0}".format(stab), tmp_path, monkeypatch)
        y, frames, f = _fields(archive)
        jump = Z_HI_DIFFUSION - Z0
        z_end = f["z"][frames[-1]]
        t_end, dt = T_DIFFUSION, DT_DIFFUSION
        err = np.abs(z_end - _diffusion_exact(y, t_end)) / jump
        y_rows = np.unique(np.round(y, 12))
        z_scheme = np.interp(y, y_rows, _diffusion_scheme(y_rows, dt, int(round(t_end / dt))))
        metrics = {
            "z_err": err.max(),
            # against the discrete scheme: no discretization error left, only the
            # rho_a(X) nonlinearity (~5e-5 at every h and dt)
            "z_vs_scheme": (np.abs(z_end - z_scheme) / jump).max(),
            # the profile really spread: without Dm the step would stay a step
            # (the value of the exact solution one diffusion length below the step)
            "z_spread": (np.interp(0.5 - np.sqrt(DM_DIFFUSION * t_end),
                                   np.sort(y), z_end[np.argsort(y)]) - Z0) / jump,
        }
        if stab == 2:
            # the conserved nodal totals are recorded on the STAB=2 path only
            metrics.update(_drifts(totals))
            _check("diffusion", metrics)
        else:
            _check("diffusion_stab0", metrics)


Z0_ROCK, Z_IN_ROCK = 1.0e-4, 3.0e-4      # rock_front (m_comp_co2_p.py)
LX_ROCK, Y_TOP_ROCK, PHI_ROCK = 0.02, 0.20, 0.435


def _rock_front_metrics(archive, totals):
    """rock_front at its end: L1 error of z against the step at
    y_f = (moles in) / (moles per pore volume) / (phi LX), per jump and strip area;
    the front position y_f; bounds; balances."""
    x, elems = _mesh(archive)
    _, frames, f = _fields(archive)
    t, co2, h2o, co2_old, dt, bc_in, bc_out, bw_in, bw_out, h2o_old = totals.T
    moles_per_pore_volume = (co2[0] + h2o[0]) / (PHI_ROCK * LX_ROCK * Y_TOP_ROCK)   # after step 1
    y_f = (dt * (bc_in + bw_in)).sum() / moles_per_pore_volume / (PHI_ROCK * LX_ROCK)
    z = f["z"][frames[-1]]
    ze = np.where(x[:, 1] < y_f, Z_IN_ROCK, Z0_ROCK)
    jump = Z_IN_ROCK - Z0_ROCK
    metrics = {
        "y_front": y_f,
        "l1": (_node_area(x, elems) * np.abs(z - ze)).sum() / (jump * LX_ROCK * Y_TOP_ROCK),
        "bound_excess": max(max(f["z"][i].max() - Z_IN_ROCK, Z0_ROCK - f["z"][i].min(), 0.0)
                            for i in frames) / jump,
    }
    metrics.update(_balances(totals))
    return metrics

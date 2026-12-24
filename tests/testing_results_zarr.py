"""
[jopmas/Claude] Compare the Zarr output of Mandyoc with the expected data.

The scenarios run by run_tests_zarr.sh write their outputs to
data/<scenario>/output_zarr with `zarr_output = True`. This module checks those
Zarr stores against the same expected ASCII files used by testing_results.py:

* mesh fields (density, temperature, ...): <field>.zarr, array <field>
  (time, z, x), in the same node order as the <field>_<step>.txt files;
* velocity: velocity.zarr, arrays vx and vz, interleaved in velocity_<step>.txt;
* surface: surface.zarr, array surface (time, x), the second column of
  surface_<step>.txt;
* step: particles_trajectories.zarr, arrays x, z, lithology and strain
  (time, id), compared particle by particle (by itag) with step_<step>_<rank>.txt;
* time: the time coordinate of the stores (Myr), compared with time_<step>.txt
  (years).

Some variables are stored as float32 in the Zarr stores (as in the .nc files
written by tapIOca), so the absolute tolerance is relative to the largest value
of each field, besides the relative tolerance of testing_results.py.
"""
import os

import pytest
import numpy as np
import numpy.testing as npt
from pathlib import Path

import zarr

from testing_results import SCENARIOS, get_test_cases, read

BASE_PATH = Path(__file__).parent.absolute()

RTOL = 2e-4  # the same as testing_results.py
ATOL_FACTOR = 1e-6  # absolute tolerance, relative to the largest |value|

MISSING = -999.0  # value of the particles that are not in a given output

# Scenarios to check, as run_tests_zarr.sh passes them (space separated); all if empty
SELECTED = os.environ.get("MANDYOC_TEST_SCENARIOS", "").split()


def selected_test_cases():
    """The test cases of testing_results.py, only of the selected scenarios"""
    return [case for case in get_test_cases() if not SELECTED or case[0] in SELECTED]


def open_store(path):
    """Open a Zarr store written by Mandyoc"""
    assert path.exists(), f"Missing Zarr store: {path}"
    return zarr.open_group(str(path), mode="r")


def time_index(group, step):
    """Index along the time dimension of the output of the given step"""
    steps = np.asarray(group["step"][:])
    index = np.flatnonzero(steps == step)
    assert index.size == 1, f"Step {step} not found in {group.store} (steps: {steps})"
    return int(index[0])


def assert_close(output, expected, name):
    output = np.asarray(output, dtype=float).ravel()
    expected = np.asarray(expected, dtype=float).ravel()
    assert output.size == expected.size, (
        f"{name}: {output.size} values in the Zarr store, {expected.size} expected"
    )
    atol = ATOL_FACTOR * (np.abs(expected).max() if expected.size else 0.0)
    npt.assert_allclose(output, expected, rtol=RTOL, atol=max(atol, 1e-18), err_msg=name)


def check_mesh_field(test_path, expected_path, field, step):
    group = open_store(test_path / f"{field}.zarr")
    expected = read(expected_path / f"{field}_{step}.txt")
    it = time_index(group, step)
    if field == "velocity":
        components = [name for name in ("vx", "vy", "vz") if name in group]
        expected = np.ravel(expected).reshape(-1, len(components))
        for i, name in enumerate(components):
            assert_close(group[name][it], expected[:, i], f"velocity/{name}")
    else:
        assert_close(group[field][it], expected, field)


def check_particles(test_path, expected_path, step, num_procs):
    group = open_store(test_path / "particles_trajectories.zarr")
    it = time_index(group, step)
    ids = np.asarray(group["id"][:])
    output = {
        name: np.asarray(group[name][it], dtype=float)
        for name in ("x", "z", "lithology", "strain")
    }

    # step_<step>_<rank>.txt: x, z, itag, layer, strain. As in the Zarr writer,
    # only the itags of the first output are kept, and later ranks overwrite.
    expected = {}
    for rank in range(num_procs):
        fname = expected_path / f"step_{step}_{rank}.txt"
        assert fname.exists(), f"Missing expected file: {fname}"
        data = np.loadtxt(fname, ndmin=2)
        for x, z, itag, layer, strain in data:
            expected[int(itag)] = (x, z, layer, strain)

    present = output["x"] != MISSING
    out_ids = ids[present]
    common = np.array(sorted(set(out_ids) & set(expected)), dtype=int)
    assert common.size > 0, "No particle of the Zarr store is in the expected files"
    missing = set(expected) & (set(ids) - set(out_ids))
    assert not missing, f"{len(missing)} expected particles missing in the Zarr store"

    pos = np.searchsorted(ids, common)
    exp = np.array([expected[i] for i in common])
    assert_close(output["x"][pos], exp[:, 0], "particles/x")
    assert_close(output["z"][pos], exp[:, 1], "particles/z")
    npt.assert_array_equal(output["lithology"][pos], exp[:, 2], err_msg="particles/lithology")
    assert_close(output["strain"][pos], exp[:, 3], "particles/strain")


def check_time(test_path, expected_path, step):
    stores = sorted(test_path.glob("*.zarr"))
    assert stores, f"No Zarr store in {test_path}"
    expected_years = np.atleast_1d(read(expected_path / f"time_{step}.txt"))
    for store in stores:
        group = open_store(store)
        it = time_index(group, step)
        time_myr = float(group["time"][it])
        npt.assert_allclose(
            time_myr * 1e6, expected_years[0], rtol=RTOL, atol=1e-6, err_msg=store.name
        )


@pytest.mark.parametrize("scenario, field, step", selected_test_cases())
def test_result_zarr(scenario, field, step):
    config = SCENARIOS[scenario]

    test_path = BASE_PATH / "data" / scenario / "output_zarr"
    expected_path = BASE_PATH / "data" / scenario / "expected"

    if not test_path.exists():
        pytest.fail(f"Simulation directory missing. Scenario {scenario} likely failed to run.")

    if field == "surface":
        group = open_store(test_path / "surface.zarr")
        expected = read(expected_path / f"surface_{step}.txt")[1]  # x and height of each point
        assert_close(group["surface"][time_index(group, step)], expected, field)
    elif field == "step":
        check_particles(test_path, expected_path, step, config.get("num_procs", 2))
    elif field == "time":
        check_time(test_path, expected_path, step)
    else:
        check_mesh_field(test_path, expected_path, field, step)

"""
Compare the Mandyoc output data with the expected data
"""
import pytest
import numpy as np
import numpy.testing as npt
from pathlib import Path


BASE_PATH = Path(__file__).parent.absolute()

MAIN_FIELDS = [
    "density",
    "heat",
    "pressure",
    "step",
    "strain",
    "strain_rate",
    "temperature",
    "time",
    "velocity",
    "viscosity",
]

MAGMATISM_FIELDS = [
    "Phi",
    "dPhi",
    "X_depletion",
]

SURFACE_FIELDS = [
    "surface",
]

# Definition of each scenario
SCENARIOS = {
    "vanKeken1997_case1a": {
        "steps": [0, 1],
        "fields": MAIN_FIELDS,
    },
    "Crameri2012_case2": {
        "steps": [0],
        "fields": MAIN_FIELDS,
        "num_procs": 1,
    },
    "continental_rift": {
        "steps": [0, 1],
        "fields": MAIN_FIELDS,
    },
    "continental_rift_with_magmatism": {
        "steps": [450],
        "fields": MAIN_FIELDS + MAGMATISM_FIELDS,
    },
    "punch": {
        "steps": [0],
        "fields": MAIN_FIELDS,
    },
    "Schmalholz_2011": {
        "steps": [0, 1],
        "fields": MAIN_FIELDS,
    },
    "two_layers_with_variable_conductivity": {
        "steps": [0, 10000],
        "fields": MAIN_FIELDS,
    },
    # periodic_boundary and sticky_blanket_air, with a surface step on the boundary between the two processes
    "periodic_box": {
        "steps": [0, 2],
        "fields": MAIN_FIELDS,
    },
    # periodic_box with a crust that goes to eclogite (rho_eclogite)
    "eclogite_box": {
        "steps": [0, 2],
        "fields": MAIN_FIELDS,
    },
    # eclogite_box with the latent heat of the transformation (latent_heat)
    "latent_heat_box": {
        "steps": [0, 20],
        "fields": MAIN_FIELDS,
    },
    # periodic_box with the density of the crust from a table of temperature and pressure (density_table)
    "density_table_box": {
        "steps": [0, 2],
        "fields": MAIN_FIELDS,
    },
    # periodic_box with a mesh refined in x and z (mesh_from_ascii)
    "refined_mesh_box": {
        "steps": [0, 2],
        "fields": MAIN_FIELDS,
    },
    # refined mesh with melting, extraction of the melt and surface diffusion. The two processes are one above the
    # other, and the surface crosses the limit between them. The melt is far from x = 0, where the
    # magma used to come out when no particle melted in the last iteration
    "refined_mesh_magmatism_box": {
        "steps": [0, 4],
        "fields": MAIN_FIELDS + MAGMATISM_FIELDS + SURFACE_FIELDS,
        "atol_factor": 1.0e-5,
    },
    # ridge that opens: new oceanic crust, residual mantle and latent heat of the melting (oceanic_crust)
    "oceanic_crust_box": {
        "steps": [0, 20],
        "fields": MAIN_FIELDS,
    },
    # oceanic_crust_box with nondimensionalization: the temperature and the layers must be those of oceanic_crust_box
    "oceanic_crust_nondimensional_box": {
        "steps": [0, 20],
        "fields": MAIN_FIELDS,
        # the velocity is of the order of 1 here (1e-10 in m/s): the round-off of the zeros is above atol
        "atol_factor": 1.0e-10,
    },
}


def read(filename):
    """
    Read the file
    """
    if "surface" in filename.name:
        args = dict(unpack=True)
    elif "time" not in filename.name:
        args = dict(unpack=True, comments="P", skiprows=2)
    else:
        args = dict(unpack=True, delimiter=":", usecols=1)
    data = np.loadtxt(filename, **args)
    return data


def get_test_cases():
    """Generates valid test combinations."""
    cases = []
    for name, config in SCENARIOS.items():
        for step in config["steps"]:
            for field in config["fields"]:
                cases.append((name, field, step))
    return cases


@pytest.mark.parametrize("scenario, field, step", get_test_cases())
def test_result(scenario, field, step):
    config = SCENARIOS[scenario]

    test_path = BASE_PATH / "data" / scenario / "output"
    expected_path = BASE_PATH / "data" / scenario / "expected"

    if not test_path.exists():
        pytest.fail(f"Simulation directory missing. Scenario {scenario} likely failed to run.")

    # Handle the 'step' field
    if field == 'step':
        num_procs = config.get("num_procs", 2)
        filenames = [f"step_{step}_{i}.txt" for i in range(num_procs)]
    else:
        filenames = [f"{field}_{step}.txt"]

    for fname in filenames:
        out_file = test_path / fname
        exp_file = expected_path / fname

        assert out_file.exists(), f"Missing output file: {out_file}"

        output = read(out_file)
        expected = read(exp_file)

        # dPhi is a small difference in single precision (up to ~1e-4): its round-off is above rtol
        atol = 1.0e-7 if field == "dPhi" else 1.0e-18
        assert output.shape == expected.shape, f"{fname}: {output.shape} values, {expected.shape} expected"
        # each column of the files with more than one (particles and surface)
        for out, exp in zip(np.atleast_2d(output), np.atleast_2d(expected)):
            # round-off of the values close to zero: relative to the largest value of the field
            atol_field = max(atol, config.get("atol_factor", 0.0) * np.abs(exp).max())
            npt.assert_allclose(out, exp, rtol=2e-4, atol=atol_field)

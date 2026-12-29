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

# Definition of each scenario
SCENARIOS = {
    "vanKeken1997_case1a": {
        "steps": [0, 1],
        "fields": MAIN_FIELDS,
    },
    "vanKeken1997_case1a_runge_kutta": {
        "steps": [0, 10],
        "fields": MAIN_FIELDS,
    },
    "vanKeken1997_case1a_3d": {
        "steps": [0, 2],
        "fields": [field for field in MAIN_FIELDS if field != "step"],
    },
    "Crameri2012_case2": {
        "steps": [0],
        "fields": MAIN_FIELDS,
        "num_procs": 1,
    },
    "Crameri2012_case2_runge_kutta": {
        "steps": [0, 20],
        "fields": ["surface", "time", "velocity"],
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
}


def read(filename):
    """
    Read the file
    """
    if "time" not in filename.name:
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
        # surface moves a few hundred meters at 150 km depth: 2e-4 would allow an error of 30 m
        rtol = 2.0e-5 if field == "surface" else 2.0e-4
        npt.assert_allclose(output, expected, rtol=rtol, atol=atol)

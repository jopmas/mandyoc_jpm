#!/usr/bin/env bash
#
# [jopmas/Claude] Run the test scenarios with `zarr_output = True` and compare
# the Zarr stores with the same expected results used by run_tests.sh.
#
# Each scenario runs in data/<scenario>/output_zarr, so the ASCII outputs of
# run_tests.sh (data/<scenario>/output) are left untouched.
#
# Usage:
#   MANDYOC=/path/to/mandyoc MPIEXEC=mpirun bash tests/run_tests_zarr.sh             # all scenarios
#   MANDYOC=/path/to/mandyoc MPIEXEC=mpirun bash tests/run_tests_zarr.sh punch ...   # only these
#
# Needs the Python packages pytest, numpy and zarr.

SCRIPT_DIR=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )

# scenarios to test (the same as run_tests.sh)
declare -a scenarios=(
    "vanKeken1997_case1a"
    "Crameri2012_case2"
    "continental_rift"
    "continental_rift_with_magmatism"
    "punch"
    "Schmalholz_2011"
    "two_layers_with_variable_conductivity"
)

# Run only the scenarios given as arguments, if any
if [ "$#" -gt 0 ]; then
    scenarios=("$@")
    export MANDYOC_TEST_SCENARIOS="$*"
fi

# Delete old test summary
rm -rf "${SCRIPT_DIR}/test_summary_zarr.txt"

# Run scenarios
for scenario in "${scenarios[@]}"
do
    echo -e "\n==> Running simulation with Zarr output: ${scenario} <==\n"

    if [ ! -d "${SCRIPT_DIR}/data/${scenario}/input" ]; then
        echo "Unknown scenario: ${scenario}"
        continue
    fi

    output="${SCRIPT_DIR}/data/${scenario}/output_zarr"

    # Remove old output
    rm -rf "${output}"

    # Copy input files
    cp -r "${SCRIPT_DIR}/data/${scenario}/input" "${output}"

    # Turn on the Zarr output (replacing the option if the scenario already sets it)
    sed -i.bak -E '/^[[:space:]]*zarr_output[[:space:]]*=/d' "${output}/param.txt" && \
        rm -f "${output}/param.txt.bak"
    echo "zarr_output = True" >> "${output}/param.txt"

    # Run the simulation
    cd "${output}" && \
        MANDYOC=${MANDYOC} bash run.sh
done

echo -e "\n==> Verifying Zarr results <==\n"

cd "${SCRIPT_DIR}" && \
    pytest -v testing_results_zarr.py --tb=line -rf | tee test_summary_zarr.txt

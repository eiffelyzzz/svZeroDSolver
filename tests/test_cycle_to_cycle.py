# SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
# SPDX-License-Identifier: BSD-3-Clause
"""Cycle-to-cycle stopping at vessel ends (SimVascular/svZeroDSolver#212)."""

import json
from pathlib import Path

import pytest

import svzerod


def read_case(name, **options):
    path = Path(__file__).parent / "cases" / f"{name}.json"
    case = json.loads(path.read_text())
    params = case["simulation_parameters"]
    params.update(
        number_of_cardiac_cycles=2,
        use_cycle_to_cycle_error=True,
        output_all_cycles=True,
        steady_initial=False,
    )
    params.update(options)
    return case


def beats(case):
    solver = svzerod.Solver(case)
    solver.run()
    # Count integrated steps independently of output sampling (#275, #276).
    steps = case["simulation_parameters"]["number_of_time_pts_per_cardiac_cycle"] - 1
    count, remainder = divmod(solver.get_step_phases().count("transient"), steps)
    assert remainder == 0
    return count


@pytest.mark.parametrize(
    "name, percent, expected",
    [
        ("closedLoopHeart_singleVessel_decomposed", 5.0, 4),
        ("closedLoopHeart_singleVessel_decomposed", 1.0, 5),
        ("closedLoopHeart_singleVessel_decomposed", 0.1, 7),
        ("closed_loop_two_hill", 1.0, 3),
    ],
)
def test_first_passing_beat(name, percent, expected):
    # First passing adjacent means from fixed ten-beat traces of all vessel
    # ends. The decomposed four-chamber model is from mrp089's #219.
    case = read_case(
        name,
        sim_cycle_to_cycle_percent_error=percent,
        output_all_cycles=False,
        output_interval=7,
    )
    assert beats(case) == expected


def internal_vessel():
    # Move both boundary conditions one junction away from the vessel.
    case = read_case("steadyFlow_R_R", rho_infty=0.0)
    del case["vessels"][0]["boundary_conditions"]
    case["junctions"] = [
        dict(
            junction_name=name,
            junction_type="NORMAL_JUNCTION",
            inlet_blocks=[before],
            outlet_blocks=[after],
        )
        for name, before, after in [
            ("I", "INFLOW", "branch0_seg0"),
            ("O", "branch0_seg0", "OUT"),
        ]
    ]
    return case


@pytest.mark.parametrize("end", ["I:branch0_seg0", "branch0_seg0:O"])
@pytest.mark.parametrize("quantity", ["pressure", "flow"])
def test_each_internal_measurement(end, quantity):
    case = internal_vessel()
    # Only one initial endpoint differs from the exact steady solution.
    case["initial_condition"] = {
        "flow_all": 5.0,
        "pressure_all": 600.0,
        "pressure:INFLOW:I": 1100.0,
        "pressure:I:branch0_seg0": 1100.0,
    }
    case["initial_condition"][f"{quantity}:{end}"] = 0.0
    assert beats(case) == 3


def test_keep_existing_cap():
    # A direct outlet remains the only cap. A transient at the internal
    # inlet alone must not cause an extension.
    case = internal_vessel()
    case["junctions"].pop()
    case["vessels"][0]["boundary_conditions"] = {"outlet": "OUT"}
    case["initial_condition"] = {
        "flow_all": 5.0,
        "pressure_all": 600.0,
        "pressure:INFLOW:I": 1100.0,
    }
    assert beats(case) == 2


def test_no_vessel_ends():
    with pytest.raises(RuntimeError, match="at least one vessel end"):
        beats(read_case("coupledBlock_closedLoopHeart_singleVessel"))


def test_internal_extension_limit():
    case = read_case("closed_loop_two_hill", maximum_extra_cycles=0)
    with pytest.raises(RuntimeError, match="maximum_extra_cycles"):
        beats(case)
    case["simulation_parameters"]["maximum_extra_cycles"] = 1
    assert beats(case) == 3


@pytest.mark.parametrize(
    "offset, initial_delta, expected",
    [(0.0, 0.0, 2), (-5e-12, 1.01e-9, 3)],
)
def test_reversing_flow(offset, initial_delta, expected):
    # A symmetric waveform has zero mean up to roundoff. Changing the first
    # of 101 samples by 1.01e-9 flips a resolved mean from +5e-12 to -5e-12.
    case = internal_vessel()
    case["simulation_parameters"].update(
        number_of_time_pts_per_cardiac_cycle=101, absolute_tolerance=1e-10
    )
    case["boundary_conditions"][0]["bc_values"] = {
        "Q": [q + offset for q in (0.0, 1.0, 0.0, -1.0, 0.0)],
        "t": [0.0, 0.25, 0.5, 0.75, 1.0],
    }
    case["boundary_conditions"][1]["bc_values"]["Pd"] = 0.0
    q0 = offset + initial_delta
    case["initial_condition"] = {
        "flow_all": q0,
        "pressure_all": 100 * q0,
        "pressure:INFLOW:I": 200 * q0,
        "pressure:I:branch0_seg0": 200 * q0,
    }
    assert beats(case) == expected


@pytest.mark.parametrize("limit", [-1, 0.5])
def test_invalid_extension_limit(limit):
    case = read_case("closed_loop_two_hill", maximum_extra_cycles=limit)
    with pytest.raises(RuntimeError, match="maximum_extra_cycles"):
        beats(case)


def test_nonperiodic_input_does_not_extend():
    # The input covers both requested beats. A third would exceed its table.
    case = internal_vessel()
    case["junctions"].pop(0)
    case["boundary_conditions"].pop(0)
    case["external_solver_coupling_blocks"] = [
        dict(name="INFLOW", type="FLOW", location="inlet",
             connected_block="branch0_seg0", periodic=False,
             values={"t": [0.0, 2.0], "Q": [1.0, 3.0]})
    ]
    case["simulation_parameters"]["cardiac_period"] = 1.0
    with pytest.raises(RuntimeError, match="nonperiodic input"):
        beats(case)

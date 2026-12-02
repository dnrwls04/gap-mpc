"""Single supported simulation/reproduction profile (not a real-car release)."""
from dataclasses import replace
from vehicle_profile import measured_config


def controller_config():
    return replace(measured_config(), local_reference=True, global_reference=False,
                   complete_bypass=True, accept_feasible_maxiter=True)


def solver_options():
    return dict(iteration_limit=20, condensing_blocks=10, backtracking_factor=.5)

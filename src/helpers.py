# helper functions shared by the python scripts of this project, which import them by name
#
# sections, each with the scripts that use it:
# MHN INPUTS: bootstrap_training.py, main_simulations.py, bootstrap_simulations.py,
#   genie/sc_masked_simulations.py
# MHN SIMULATION: main_simulations.py, bootstrap_simulations.py, genie/sc_masked_simulations.py

# load packages
import numpy as np
import pandas as pd

##### MHN INPUTS
####################################################################################################


def load_states(events_path, drop_excluded=False):
    """Load an observation x event matrix from an events.csv.

    With drop_excluded, the cases flagged for training exclusion are removed and the
    training_include column is required; otherwise the column is only dropped if it is present
    and every row is kept.

    The matrix has to be numeric 0/1 data without missing values, and its event names have to be
    unique, as they index the theta columns positionally.
    """
    states = pd.read_csv(events_path, index_col=0)

    # apply the training exclusion flag if asked to, then drop it either way
    if drop_excluded:
        if "training_include" not in states.columns:
            raise ValueError(f"events.csv has no training_include column: {events_path}")
        states = states[states["training_include"]]
    states = states.drop(columns="training_include") if "training_include" in states.columns else states

    # check df if compatible with mhn
    states = states.apply(pd.to_numeric, errors="coerce")
    is_numeric = states.notna().all().all()
    is_binary = states.isin([0, 1]).all().all()
    if not (is_numeric and is_binary):
        raise ValueError(
            f"{events_path} is not fully numeric 0/1 data without missing values "
            f"(after dropping training_include col)."
        )

    # event names index the theta columns positionally, so they have to be unique
    if states.columns.duplicated().any():
        dupes = sorted(states.columns[states.columns.duplicated()].unique())
        raise ValueError(f"duplicated event names in {events_path}: {dupes}")

    return states


def check_events(model_events, state_events, model_path, events_path):
    """Check that a model and a state matrix consider the same events in the same order.

    This should be always the case so the function hard-errors if not.
    """
    if model_events is None:
        raise ValueError(f"model has no event names in its header: {model_path}")

    model_events = list(model_events)
    state_events = list(state_events)

    if set(model_events) != set(state_events):
        only_model = sorted(set(model_events) - set(state_events))
        only_states = sorted(set(state_events) - set(model_events))
        raise ValueError(
            f"event mismatch between {model_path} and {events_path}: "
            f"only in model {only_model}, only in states {only_states}"
        )

    if model_events != state_events:
        raise ValueError(
            f"{model_path} and {events_path} hold the same events in a different order. "
            f"the states are matched to theta positionally, so the orders have to agree"
        )


def group_by_state(states_values):
    """Group observation indices by their state.

    Returns the distinct states and, for each of them, the indices of the observations carrying
    it. Both follow the order in which the states first appear in the data, and the observations
    keep their original order within each group.
    """

    # get the unique states and their indices
    uniq_states, inverse = np.unique(states_values, axis=0, return_inverse=True)
    inverse = np.asarray(inverse).ravel()

    # split the observation indices by unique state group, keeping the original order inside each group
    order = np.argsort(inverse, kind="stable")
    members = np.split(order, np.cumsum(np.bincount(inverse, minlength=len(uniq_states)))[:-1])

    # sort the groups by the position at which each of them first occurs
    _, first_pos = np.unique(inverse, return_index=True)
    group_order = np.argsort(first_pos)

    # return unique states and their member sets by index in order of appearance in input data
    return uniq_states[group_order], [members[g] for g in group_order]

####################################################################################################

##### MHN SIMULATION
####################################################################################################

def simulate_block(model, initial_state, n_sims):
    """Simulate n_sims trajectories from one initial state until no event is left to accumulate.

    Returns an (n_sims, n_events) array holding the time at which each event accumulated, in the
    model's event order. Events already present in initial_state have no accumulation time and
    are returned as NaN.
    """
    n_events = model.log_theta.shape[1]

    # simulate: n_sims times, from initial_state until all events have accumulated (timed=np.inf),
    # return accumulation times paired to event indices
    traj_events, traj_times = model.sample_trajectories(
        trajectory_num=n_sims,
        initial_state=initial_state,
        output_event_names=False,
        timed=np.inf,
        return_event_times=True,
    )

    # make array from index sequences, check that it yields the expected shape
    idx_mat = np.array(traj_events, dtype=np.intp)
    if idx_mat.shape != (n_sims, n_events):
        raise RuntimeError(
            f"expected {n_sims} trajectories over {n_events} events, got array of shape "
            f"{idx_mat.shape} - trajectories did not run to completion"
        )

    # make array from accumulation times, events already present in initial_state come back as None and become NaN here
    tim_mat = np.array(traj_times, dtype=np.float64)

    # scatter each time into the column of its own event
    block = np.empty((n_sims, n_events), dtype=np.float64)
    np.put_along_axis(block, idx_mat, tim_mat, axis=1)

    # return the filled block
    return block

####################################################################################################

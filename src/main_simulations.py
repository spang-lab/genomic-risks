# this script takes the oMHNs from the main analysis and their associated observation x event dfs
# and forward-simulates from them each obs n_sims times, each time starting from its observed state
# until all possible events have accumulated. then store from each simulation the times at which 
# each event accumulated alongside the observation ID and trajectory index.
# if observations share the same initial state, the simulation results of the first
# observation are reused for all subsequent observations of the same initial state
#
# because the output is too large to hold in memory (the five cancer types come to ~317 million
# rows and ~190 GB of gzipped csv), it is not assembled as one dataframe but streamed: only the
# n_sims x n_events block of the state currently being simulated is ever materialised, and it is
# appended to an open csv writer. reusing the block of a duplicate state therefore only works while
# that block is still in hand, which is why the observations are not walked in file order but
# grouped by their initial state. groups are visited in order of their first appearance in
# events.csv, and every row records its producing state_id anyway
#
# events that are already present in an observation's initial state have no accumulation time and
# are written as empty fields rather than as NaN, so that reading the output into R yields NA

##### set up environment
####################################################################################################

# load packages
from pathlib import Path
import json
import numpy as np
import pandas as pd
from tqdm.auto import tqdm
import mhn
from mhn.model import oMHN
import pyarrow as pa
import pyarrow.csv as pcsv

# load helpers shared with other scripts (helpers.py expected in the same dir)
from helpers import load_states, check_events, group_by_state, simulate_block

# set parent directory containing the subdirectories to process (must be a relative path)
parent_dir = "results"

# set relative file paths expected inside each subdirectory
model_relpath = "training/theta_sym_1se.csv"
events_relpath = "training/events.csv"

# set relative output directory and filenames written inside each subdirectory
out_reldir = "simulation"
out_filename = "simulations.csv.gz"
meta_filename = "simulations_meta.json"

# set number of simulations per state
n_sims = 20000

# check parent directory
parent_path = Path(parent_dir)
if not parent_path.exists() or not parent_path.is_dir():
    raise ValueError(f"parent_dir does not exist or is not a directory: {parent_dir}")

# enumerate immediate subdirectories
subdirs = sorted(p for p in parent_path.iterdir() if p.is_dir())

# set seed for sim reproducibility
seed = 1
np.random.seed(seed)

####################################################################################################

##### define a local helper function - only used in the script at hand
####################################################################################################

def load_simulation_inputs(subdir):
    """Load the oMHN and the observation x event matrix of a subdirectory and checks event sets.

    Returns None if the subdirectory does not hold both required files.
    """
    model_path = subdir / model_relpath
    events_path = subdir / events_relpath

    if not (model_path.is_file() and events_path.is_file()):
        return None

    states = load_states(events_path)
    model = oMHN.load(str(model_path))

    # check that model and observation df have same events in identical order
    check_events(model.events, states.columns, model_path, events_path)

    return model, states

####################################################################################################

##### run simulations and stream results to file
####################################################################################################

# iterate over subdirectories
for subdir in subdirs:

    # load model and states, skipping subdirs without the required files
    loaded = load_simulation_inputs(subdir)
    if loaded is None:
        continue
    model, states = loaded

    # get events and their n
    events = list(states.columns)
    n_events = len(events)
    n_obs = len(states)

    # pin dtype and convert row labels for positional indexing
    states_values = states.to_numpy(dtype=np.int32, copy=False)
    states_index = states.index.to_numpy()

    # group the observations by their initial state, so we simulate once and then
    # assign results to each member observation of state group while still in memory
    uniq_states, members = group_by_state(states_values)
    n_uniq = len(uniq_states)

    # prepare the output directory and paths
    out_dir = subdir / out_reldir
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / out_filename
    meta_path = out_dir / meta_filename

    # report starting the sims for dir
    print(
        f"\n{subdir.name}: {n_obs} observations ({n_uniq} distinct states), {n_events} events, "
        f"{n_sims} simulations each -> {n_obs * n_sims:,} rows",
        flush=True,
    )

    # fix the output schema that arrow needs to start the data stream. record batches need the same cols:
    # note that this is shared with main_simulations.py and expected by the R processing scripts
    schema = pa.schema(
        [("state_id", pa.string()), ("trajectory_idx", pa.int32())]
        + [(event, pa.float64()) for event in events]
    )

    # make a reusable vector of trajectory indices
    traj_arr = pa.array(np.arange(1, n_sims + 1, dtype=np.int32))

    # open the writer and stream one batch per observation into it
    sink = pa.output_stream(str(out_path), compression="gzip")
    writer = pcsv.CSVWriter(sink, schema)
    try:

        # iterate over distinct states
        for state_idx in tqdm(
            range(n_uniq),
            total=n_uniq,
            desc=f"Sampling trajectories for subdirectory {subdir.name}",
        ):

            # run simulation, get (n_sims, n_events) array holding accumulation times
            block = simulate_block(model, uniq_states[state_idx], n_sims)

            # convert the block to arrow. have the numpy nans become arrow nulls, 
            # these are written as empty cells to the csv and read by R as NA
            null_mask = np.isnan(block)
            event_arrays = [
                pa.array(block[:, col_idx], mask=null_mask[:, col_idx])
                for col_idx in range(n_events)
            ]

            # write one block per observation carrying this state
            for obs_idx in members[state_idx]:
                state_id = str(states_index[obs_idx])
                writer.write(
                    pa.RecordBatch.from_arrays(
                        [
                            pa.array(np.full(n_sims, state_id, dtype=object), type=pa.string()),
                            traj_arr,
                        ]
                        + event_arrays,
                        schema=schema,
                    )
                )
    finally:
        writer.close()
        sink.close()

    # record what produced this output, as the seed alone does not pin the results down: they also
    # depend on n_sims and on the subdirectories processed before this one
    with open(meta_path, "w") as file:
        json.dump(
            {
                "subdir": subdir.name,
                "model": (subdir / model_relpath).as_posix(),
                "events": (subdir / events_relpath).as_posix(),
                "n_obs": int(n_obs),
                "n_unique_states": int(n_uniq),
                "n_events": int(n_events),
                "n_sims": int(n_sims),
                "n_rows": int(n_obs * n_sims),
                "seed": int(seed),
                "subdir_order": [p.name for p in subdirs],
                "duplicate_states_reused": True,
                "mhn_version": mhn.__version__,
            },
            file,
            indent=4,
        )

####################################################################################################

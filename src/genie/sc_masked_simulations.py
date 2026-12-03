# this script forward-simulates the subclonally-masked GENIE samples on the oMHNs of the main
# analysis, using the respective cancer-type-specific event set main analysis model. 
# the simulation procedure is methodologically identical to the main analysis.
#
# like the main analysis, output is streamed rather than assembled: only the n_sims x n_events block
# of the state currently being simulated is ever materialised, and observations are walked grouped
# by initial state so a state shared by several patients is simulated once. events already present
# in an observation's initial state are written as empty fields, so R reads them as NA
#
# note on the seed: this run shares the main analysis seed. the two cohorts are disjoint and their
# unique states are visited in a different order, so the shared stream is consumed differently and
# no trajectory is reproduced - measured cross-cohort correlation is the same whether the seeds
# agree or differ

##### set up environment
####################################################################################################

# load packages
from pathlib import Path
import sys
import json
import numpy as np
import pandas as pd
from tqdm.auto import tqdm
import mhn
from mhn.model import oMHN
import pyarrow as pa
import pyarrow.csv as pcsv

# load helpers shared with the main analysis
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from helpers import load_states, check_events, group_by_state, simulate_block

# set parent directory holding the per-cancer-type subdirectories (must be a relative path)
parent_dir = "results"

# set relative path of the main analysis model expected inside each subdirectory
model_relpath = "training/theta_sym_1se.csv"

# set the directory holding the masked GENIE states, and the filename pattern within it
genie_events_dir = "results/misc/genie/events"
events_filename = "{name}_events_sc_masked.csv"

# set the output directory and filename patterns
out_dir = "results/misc/genie/simulations"
out_filename = "{name}_sc_masked_sims.csv.gz"
meta_filename = "{name}_sc_masked_sims_meta.json"

# set number of simulations per state, matching the main analysis
n_sims = 20000

# set seed for sim reproducibility - to be 100% sure about desynchronised RNG, pick 
# a different seed than the main sims
seed = 2

# check parent directory
parent_path = Path(parent_dir)
if not parent_path.exists() or not parent_path.is_dir():
    raise ValueError(f"parent_dir does not exist or is not a directory: {parent_dir}")

# check the directory holding the masked GENIE states
genie_events_path = Path(genie_events_dir)
if not genie_events_path.is_dir():
    raise ValueError(
        f"genie_events_dir does not exist or is not a directory: {genie_events_dir} - "
        f"run src/genie/compile_events.R first"
    )

# prepare the output directory
out_path_dir = Path(out_dir)
out_path_dir.mkdir(parents=True, exist_ok=True)

# enumerate immediate subdirectories
subdirs = sorted(p for p in parent_path.iterdir() if p.is_dir())

# set seed for sim reproducibility
np.random.seed(seed)

####################################################################################################

##### run simulations and stream results to file
####################################################################################################

# iterate over subdirectories
for subdir in subdirs:

    # skip subdirectories that hold no main analysis model. this is what keeps the loop off
    # results/misc, which holds the GENIE inputs rather than a cancer type
    model_path = subdir / model_relpath
    if not model_path.is_file():
        continue

    # require the matching masked states file; report and skip if missing, as a cancer type
    # without compiled GENIE states is a gap worth seeing rather than passing over silently
    events_path = genie_events_path / events_filename.format(name=subdir.name)
    if not events_path.is_file():
        print(f"ERROR: no masked GENIE states for '{subdir.name}': {events_path}", flush=True)
        continue

    # load the masked GENIE states and the main analysis model
    states = load_states(events_path)
    model = oMHN.load(str(model_path))

    # check that model and states carry the same events in the same order. the two come from
    # different directories here, so this is the guard that makes the run correct at all
    check_events(model.events, states.columns, model_path, events_path)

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

    # build the output paths
    sims_path = out_path_dir / out_filename.format(name=subdir.name)
    meta_path = out_path_dir / meta_filename.format(name=subdir.name)

    # report starting the sims for dir
    print(
        f"\n{subdir.name}: {n_obs} masked GENIE observations ({n_uniq} distinct states), "
        f"{n_events} events, {n_sims} simulations each -> {n_obs * n_sims:,} rows",
        flush=True,
    )

    # fix the output schema that arrow needs to start the data stream. record batches need the same
    # cols: note that this matches src/main_simulations.py and is expected by the R processing
    schema = pa.schema(
        [("state_id", pa.string()), ("trajectory_idx", pa.int32())]
        + [(event, pa.float64()) for event in events]
    )

    # make a reusable vector of trajectory indices
    traj_arr = pa.array(np.arange(1, n_sims + 1, dtype=np.int32))

    # open the writer and stream one batch per observation into it
    sink = pa.output_stream(str(sims_path), compression="gzip")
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
                "model": model_path.as_posix(),
                "events": events_path.as_posix(),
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

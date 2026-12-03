# this script derives from the bootstrapped oMHNs of src/bootstrap_training.py per-replicate event
# risk scores. for each replicate it forward-simulates all patients on that replicate's model,
# hands the simulations to R for scoring and keeps only the resulting patient x event matrix
#
# the simulation and scoring procedures are analogous to the main analysis
#
# the simulations themselves are never kept: at 20k trajectories per patient one replicate is
# 22-66 GB, so they are written to a scratch file, read once by R and deleted again. the scratch
# file is deleted in a finally block, so it also goes when R fails or the run is interrupted. the
# scratch directory must exist and be empty before the run and is never emptied automatically, so
# anything left in it stops the next run instead of being silently deleted
#
# all patients are simulated on every replicate, including those that the resample did not draw
# and those flagged for training exclusion, i.e., more simulated patients are unknown to the model
# for the simulations, and the subsequent score comparisons can be done on the full patient set
#
# scoring is done by src/process_simulations_cl.R, which shares src/helpers.R with the main analysis
# in src/process_main_simulations.R, so both score events with the same code

##### set up environment
####################################################################################################

# load packages
from pathlib import Path
from zlib import crc32
import shutil
import subprocess
import time
import numpy as np
import pandas as pd
from tqdm.auto import tqdm
import pyarrow as pa
import mhn
from mhn.model import oMHN

# load helpers shared with other scripts (helpers.py expected in the same dir)
from helpers import load_states, check_events, simulate_block

# set parent directory containing the subdirectories to process (must be a relative path)
parent_dir = "results"

# set relative file paths expected inside each subdirectory
events_relpath = "training/events.csv"
theta_reldir = "bootstrap/theta"

# set relative output directory written inside each subdirectory
risks_reldir = "bootstrap/risks"

# set the R script doing the scoring, relative to the repository root
r_script = "src/process_simulations_cl.R"

# set number of simulations per state, matching the main analysis
n_sims = 20000

# set base seed for sim reproducibility. see next comment for details
base_seed = 1

# this switch determines whether per-theta simulations should share the base seed. 
# our recommendation is for this to be False, and that's how we ran the analysis.
# because the seed is re-set within the for-loop over thetas before simulating,
# sharing the base seed means that all simulations are based on the same RNG stream,
# so that the thetas become the only source of variance. we felt this may wrongly represent
# a "simulation analysis" where simulation noise is expected on top of model noise.
# so for the recommended setting (False), a unique seed will be derived for each theta
# iteration, making the RNG streams are independent across simulations while still being 
# individually reproducible because we record the seeds in bootstrap/risks/manifest_risks.csv
shared_sim_seed = False

# set the directory for the transient simulation files. 
# we set up this schema of transient files alongside strict checks on the host memory availability
# for group-internal computing infrastructure reasons. Reproducers are welcome to change the way
# the transient file is stored, but note that writing/reading e.g., over NFS may add substantially
# to an already extensive runtime. the absolute dirpath below is required to already exist and be 
# empty, and is never created or cleaned out automatically
scratch_dir = ""  # placeholder, must be set before running

# set the largest amount of scratch space one simulation file may occupy, in GB of 10^9 bytes
max_scratch_gb = 100
max_scratch_bytes = max_scratch_gb * 1000 ** 3

# set how many rows are handed to the feather writer at a time; caps the extra memory the writing
# needs on top of the simulation matrix itself
write_batch_rows = 250_000

# check parent directory
parent_path = Path(parent_dir)
if not parent_path.exists() or not parent_path.is_dir():
    raise ValueError(f"parent_dir does not exist or is not a directory: {parent_dir}")

# check that the scoring script is reachable, i.e. that we run from the repository root
if not Path(r_script).is_file():
    raise ValueError(f"{r_script} not found - run this script from the repository root")
if shutil.which("Rscript") is None:
    raise ValueError("Rscript not found on PATH - this script needs R to score the simulations")

# enumerate immediate subdirectories
subdirs = sorted(p for p in parent_path.iterdir() if p.is_dir())

# check the scratch directory. it is neither created nor emptied here on purpose: an existing,
# empty directory is the only state this script will accept, so it can never write into a path
# that holds something else. a directory left non-empty by an earlier run that was killed hard
# enough to skip its cleanup therefore has to be cleared by hand, which is the point - it says
# something went wrong rather than quietly deleting whatever is in there
if not scratch_dir:
    raise ValueError("scratch_dir is not set - point it at an existing, empty directory on local disk")
scratch_path = Path(scratch_dir)
if not scratch_path.is_dir():
    raise ValueError(f"scratch_dir does not exist or is not a directory: {scratch_path}")
existing = sorted(scratch_path.iterdir())
if existing:
    raise ValueError(
        f"scratch_dir is not empty: {scratch_path} holds {len(existing)} entries "
        f"(e.g. {', '.join(p.name for p in existing[:3])}) - empty it before running"
    )
print(f"scratch directory: {scratch_path} (limit {max_scratch_gb} GB per simulation file)", flush=True)
print(f"mhn {mhn.__version__}, CUDA: {mhn.cuda_available()} (simulation is CPU-only either way)", flush=True)

####################################################################################################

##### define helper functions private to this script
####################################################################################################

def simulate_replicate(model, states_values, times_mat, n_sims):
    """Forward-simulate every state until all events have accumulated, into a preallocated matrix.

    Row block [i*n_sims, (i+1)*n_sims) holds the trajectories of state i. Events already present
    in the initial state get NaN, which the feather writer turns into a null and R reads as NA,
    the same convention the main analysis uses.

    States that were already simulated have their block copied instead of being simulated again,
    so a state shared by several patients is only simulated once per replicate, analogous to
    the main analysis

    Automatically fills the pre-initialised times_mat, returns how many states were actually simulated.
    """

    # get sample count
    n_obs = states_values.shape[0]

    # init record of seen states
    seen_states = {}

    # iterate over samples
    for obs_idx in range(n_obs):

        # get the initial state
        initial_state = states_values[obs_idx]

        # get the output rows this block will occupy
        base_out = obs_idx * n_sims
        out_slice = slice(base_out, base_out + n_sims)

        # if this exact state was simulated before, copy its block
        state_key = initial_state.tobytes()
        src_base = seen_states.get(state_key)
        if src_base is not None:
            times_mat[out_slice] = times_mat[src_base:src_base + n_sims]
            continue

        # otherwise, run the actual simulations for the sample/state
        # and immediately populate the respective rows of the output
        # note that this simulation helper function is shared with the main analysis
        times_mat[out_slice] = simulate_block(model, initial_state, n_sims)

        # record the simulated state as seen
        seen_states[state_key] = base_out

    return len(seen_states)


def estimate_sims_feather_bytes(n_out, n_events, state_index, n_sims):
    """Estimate the bytes of one replicate's feather file from its schema, scaled up by 1%."""
    data = n_out * n_events * 8
    traj = n_out * 4
    ids = sum(len(str(state).encode()) for state in state_index) * n_sims + n_out * 4
    return int((data + traj + ids) * 1.01)


def write_sims_feather(path, times_mat, state_index, events, n_sims, batch_rows):
    """Write a simulation matrix in row batches as a feather file for R's arrow::read_feather()."""

    # define the output schema per row - note that this is shared with main_simulations.py
    # and expected by the R processing scripts
    schema = pa.schema(
        [("state_id", pa.string()), ("trajectory_idx", pa.int32())]
        + [(event, pa.float64()) for event in events]
    )

    n_out = times_mat.shape[0]
    with pa.OSFile(str(path), "wb") as sink:
        with pa.ipc.new_file(sink, schema) as writer:
            for start in range(0, n_out, batch_rows):
                stop = min(start + batch_rows, n_out)
                rows = np.arange(start, stop)

                # derive the identifying columns from the row positions rather than holding
                # full-length copies of them alongside the matrix
                ids = state_index[rows // n_sims]
                traj = (rows % n_sims + 1).astype(np.int32)

                # events already present at observation are written as nulls rather than as NaN,
                # the same convention main_simulations.py uses for its csv output
                cols = []
                for j in range(times_mat.shape[1]):
                    col = np.ascontiguousarray(times_mat[start:stop, j])
                    cols.append(pa.array(col, mask=np.isnan(col)))

                writer.write_batch(pa.record_batch(
                    [pa.array(ids), pa.array(traj)] + cols, schema=schema,
                ))


# fix the manifest column order, so the file stays readable and stable across runs
manifest_cols = [
    "rep", "subdir", "base_seed", "seed", "shared_sim_seed", "n_states", "n_states_simulated",
    "n_sims", "n_events",
    "n_events_scored", "theta_file", "sims_bytes", "sim_runtime_s", "score_runtime_s",
    "total_runtime_s", "mhn_version",
]

####################################################################################################

##### simulate each replicate and score it
####################################################################################################

# initialise the closing report - one line per subdir
run_summary = []

# iterate over subdirectories
for subdir in subdirs:

    # load the patient states, skipping subdirs without an events file
    events_path = subdir / events_relpath
    if not events_path.is_file():
        continue
    states = load_states(events_path)

    # find the bootstrap models, skipping subdirs that have none yet
    theta_dir = subdir / theta_reldir
    theta_files = sorted(theta_dir.glob("theta_b*.csv")) if theta_dir.is_dir() else []
    if not theta_files:
        continue

    # get and count events and observations, calc total output rows
    events_file_order = list(states.columns)
    n_events = len(events_file_order)
    n_obs = len(states)
    n_out = n_obs * n_sims

    # pull states into a numpy view once
    states_values = states.to_numpy(dtype=np.int32, copy=False)

    # prepare the output directory
    out_dir = subdir / risks_reldir
    out_dir.mkdir(parents=True, exist_ok=True)

    # refuse to start this subdirectory unless the scratch directory is in the expected state and
    # its filesystem has room to spare. checked per subdirectory rather than once at startup, so
    # that a file leaked by an earlier replicate is caught before the next one is written
    needed = estimate_sims_feather_bytes(n_out, n_events, states.index.to_numpy(), n_sims)
    free = shutil.disk_usage(scratch_path).free
    existing = sorted(scratch_path.iterdir())
    if existing:
        raise RuntimeError(
            f"scratch directory {scratch_path} is not empty before starting {subdir.name}: "
            f"{len(existing)} entries (e.g. {', '.join(p.name for p in existing[:3])}). a previous "
            f"simulation file was not cleaned up - check what happened and empty it before rerunning"
        )
    if free < 2 * max_scratch_bytes:
        raise RuntimeError(
            f"{scratch_path} has {free / 1e9:.1f} GB free, which is less than twice the "
            f"{max_scratch_gb} GB limit per simulation file - free up space or lower max_scratch_gb "
            f"only if you are sure the filesystem can take it"
        )
    if needed > 0.9 * max_scratch_bytes:
        raise RuntimeError(
            f"{subdir.name} would need {needed / 1e9:.1f} GB per simulation file, more than 90% of "
            f"the {max_scratch_gb} GB limit - raise max_scratch_gb or lower n_sims"
        )

    print(
        f"\n{subdir.name}: {n_obs} patients, {n_events} events, {n_sims} sims -> "
        f"{n_out:,} trajectories ({needed / 1e9:.1f} GB per replicate), "
        f"{len(theta_files)} bootstrap models found",
        flush=True,
    )

    # allocate the simulation matrix once and reuse it across replicates: every cell is rewritten
    # each time, and reallocating tens of GB per replicate would only cost time
    times_mat = np.empty((n_out, n_events), dtype=np.float64)
    state_index = states.index.to_numpy()

    # collect one row of metadata per replicate, carrying over the rows of replicates that an
    # earlier run already scored, so that resuming does not overwrite the manifest with only
    # the replicates scored in this run
    manifest_path = out_dir / "manifest_risks.csv"
    previous = {}
    if manifest_path.is_file():
        previous = {int(row["rep"]): row for row in
                    pd.read_csv(manifest_path).to_dict(orient="records")}

    manifest = []
    subdir_start = time.time()

    # iterate over the bootstrap models
    for theta_path in tqdm(theta_files, desc=f"Scoring bootstrap replicates for {subdir.name}"):

        rep = int(theta_path.stem.split("_b")[-1])
        out_path = out_dir / f"base_event_risks_b{rep:03d}.csv"

        # a replicate that was already scored is kept as it is, so an interrupted run resumes
        if out_path.is_file():
            if rep in previous:
                manifest.append(previous[rep])
            continue

        rep_start = time.time()

        # load this replicate's model. the scoring compares model and states column by column,
        # so a differing event order is rejected here just as a differing event set is
        model = oMHN.load(str(theta_path))
        check_events(model.events, events_file_order, theta_path, events_path)

        # derive this replicate's seed and hand it to the legacy stream the Gillespie draws from,
        # unless the replicates were deliberately put on one shared stream (see shared_sim_seed)
        if shared_sim_seed:
            rep_seed = base_seed
        else:
            entropy = [base_seed, crc32(subdir.name.encode()), rep]
            rep_seed = int(np.random.SeedSequence(entropy).generate_state(1, dtype=np.uint32)[0])

        # set the seed for this replicate's simulations
        np.random.seed(rep_seed)

        # simulate
        n_simulated = simulate_replicate(model, states_values, times_mat, n_sims)
        sim_runtime = time.time() - rep_start

        # get path/filename for the transient file about to be written
        sims_path = scratch_path / f"sims_{subdir.name}_b{rep:03d}.feather"

        # last check right before anything is written, against the size this file will have
        will_need = estimate_sims_feather_bytes(n_out, n_events, state_index, n_sims)
        if will_need > max_scratch_bytes:
            raise RuntimeError(
                f"writing {sims_path.name} would take {will_need / 1e9:.1f} GB, above the "
                f"{max_scratch_gb} GB limit set by max_scratch_gb - nothing was written"
            )

        
        try:
            # write the file
            write_sims_feather(sims_path, times_mat, state_index, model.events, n_sims, write_batch_rows)
            sims_bytes = sims_path.stat().st_size

            # last fallback - if true file size after writing actually exceeds the desired limit, 
            # contrary to the size estimation checked above, hard-error
            if sims_bytes > max_scratch_bytes:
                raise RuntimeError(
                    f"{sims_path.name} came out at {sims_bytes / 1e9:.1f} GB, above the "
                    f"{max_scratch_gb} GB limit (estimated {will_need / 1e9:.1f} GB) - the file is "
                    f"removed and the run stops, as the size estimate cannot be trusted"
                )
            
            # run the scoring script
            score_start = time.time()
            subprocess.run(
                ["Rscript", r_script, str(sims_path), str(subdir / events_relpath),
                 str(out_path), subdir.name],
                check=True,
            )
            score_runtime = time.time() - score_start

        # whether R processing finished successfully or not, remove the transient file
        finally:
            sims_path.unlink(missing_ok=True)

        # read back what R wrote, only to record its shape in the manifest
        risks = pd.read_csv(out_path, index_col=0, nrows=0)

        manifest.append({
            "rep": rep,
            "subdir": subdir.name,
            "base_seed": base_seed,
            "seed": rep_seed,
            "shared_sim_seed": shared_sim_seed,
            "n_states": n_obs,
            "n_states_simulated": n_simulated,
            "n_sims": n_sims,
            "n_events": n_events,
            "n_events_scored": risks.shape[1],
            "theta_file": theta_path.name,
            "sims_bytes": sims_bytes,
            "sim_runtime_s": sim_runtime,
            "score_runtime_s": score_runtime,
            "total_runtime_s": time.time() - rep_start,
            "mhn_version": mhn.__version__,
        })

        # rewrite the manifest after every replicate, so an interrupted run keeps its finished
        # replicates documented instead of losing all of them
        pd.DataFrame(manifest)[manifest_cols].to_csv(out_dir / "manifest_risks.csv", index=False)

    # write the manifest once more after the loop, as a run that resumed a finished subdirectory
    # skips every replicate and would otherwise never reach the write inside the loop
    if manifest:
        pd.DataFrame(manifest)[manifest_cols].to_csv(manifest_path, index=False)

    # release the simulation matrix before moving on to the next, possibly larger, subdirectory
    del times_mat

    n_done = len(sorted(out_dir.glob("base_event_risks_b*.csv")))
    run_summary.append((subdir.name, len(theta_files), n_done, len(manifest)))
    print(
        f"finished subdirectory {subdir.name} in {(time.time() - subdir_start) / 3600:.2f} h: "
        f"{len(manifest)} replicates scored now, {n_done} of {len(theta_files)} present in total",
        flush=True,
    )

####################################################################################################

##### report across all subdirectories
####################################################################################################

print("\nbootstrap simulation and scoring done", flush=True)
for name, n_models, n_done, n_new in run_summary:
    print(f"  {name:10s} {n_done:4d} of {n_models:4d} replicates scored ({n_new} in this run)", flush=True)

####################################################################################################

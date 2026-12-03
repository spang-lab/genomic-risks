# this script bootstraps the oMHN training: for each cancer type/subdirectory 
# it draws n_boot resamples of the training data (with replacement, same size as 
# the original data) and trains one oMHN per resample
#
# cross-validation is deliberately NOT repeated: every resample is trained with the lambda that
# the main run selected by the 1-SE rule
#
# results are written per subdirectory to bootstrap/ and a manifest is recorded alongside
# detailing training params, metadata and reproduction params

##### set up environment
####################################################################################################

# load packages
from pathlib import Path
from zlib import crc32
import json
import time
import numpy as np
import pandas as pd
from tqdm.auto import tqdm
import mhn
from mhn.optimizers import oMHNOptimizer

# load helpers, which sit next to this script and are found because python puts the script's own
# directory on the module search path
from helpers import load_states, check_events

# set parent directory containing the subdirectories to process (must be a relative path)
parent_dir = "results"

# set relative file paths expected inside each subdirectory
events_relpath = "training/events.csv"
meta_relpath = "training/theta_sym_1se_meta.json"
model_relpath = "training/theta_sym_1se.csv"

# set relative output directory written inside each subdirectory
out_reldir = "bootstrap"

# set number of bootstrap replicates per subdirectory
n_boot = 10

# set base seed; the actual seed of a replicate is derived from it together with the subdirectory
# name and the replicate index, so that any replicate is reproducible on its own and replicates can
# be added later without changing the ones already drawn
base_seed = 1

# when bootstrapping the training data, it can happen that an event is completely absent in the 
# bootstrapped data. It's generally not recommended to train MHNs including such events, because 
# the theoretical base rate would be -Inf which violates an assumption of the model. In the main
# data prep, this is explicitly avoided by requiring a minimum absolute incidence per event.
# To avoid this unintended behavior in the bootstrap analysis, we redraw the bootstrapped data
# in the unlikely case that any event is completely absent. the script hard-errors if
# the last permitted redraw still has absent events. 
max_redraws = 5

# check parameters
if n_boot is None:
    raise ValueError("n_boot is not set - choose the number of bootstrap replicates before running")
if not (isinstance(n_boot, int) and n_boot > 0):
    raise ValueError(f"n_boot must be a positive integer, got {n_boot!r}")

# check parent directory
parent_path = Path(parent_dir)
if not parent_path.exists() or not parent_path.is_dir():
    raise ValueError(f"parent_dir does not exist or is not a directory: {parent_dir}")

# enumerate immediate subdirectories
subdirs = sorted(p for p in parent_path.iterdir() if p.is_dir())

# note the environment, as CPU and GPU accumulate the gradient differently and results are
# therefore not bit-identical across machines
cuda_status = mhn.cuda_available()
cuda_ok = cuda_status == mhn.CUDA_AVAILABLE
print(f"mhn {mhn.__version__}, CUDA: {cuda_status}", flush=True)

# note that the training itself draws no random numbers at all (L-BFGS-B and the independence-model
# initialisation are both deterministic), so mhn.set_seed() is not needed here - the resampling is
# the only source of randomness and uses its own generator

####################################################################################################

##### helper functions - only used in the script at hand
####################################################################################################

def load_training_inputs(subdir):
    """Load the training data and the main run's lambda for a subdirectory.

    Applies the same exclusions and checks as the original training script: cases flagged for
    training exclusion are removed and the remaining matrix must be fully numeric 0/1 data.

    Returns None if the subdirectory does not hold all required files.
    """

    # get paths relative to given subdir
    events_path = subdir / events_relpath
    meta_path = subdir / meta_relpath
    model_path = subdir / model_relpath

    # skip subdirs that do not contain all required files
    if not (events_path.is_file() and meta_path.is_file() and model_path.is_file()):
        return None

    # load observed states, dropping the cases flagged for training exclusion
    states = load_states(events_path, drop_excluded=True)

    # make sure training data and main model share identical event sets in identical order, as
    # otherwise the lambda recorded for the main model does not belong to these data
    main_events = list(pd.read_csv(model_path, index_col=0, nrows=0).columns)
    check_events(main_events, states.columns, model_path, events_path)

    # take the lambda that the main run selected by the 1-SE rule
    with open(meta_path) as file:
        meta = json.load(file)
    if "lambda" not in meta:
        raise ValueError(f"no lambda recorded in {meta_path}")
    lam = float(meta["lambda"])
    if not np.isfinite(lam) or lam <= 0:
        raise ValueError(f"lambda recorded in {meta_path} is not a positive finite number: {lam}")

    return states, lam


def draw_resample(states_values, subdir_name, rep):
    """Draw one bootstrap resample of the rows of states_values.

    Rows are drawn with replacement to the size of the original data. The generator is derived
    from (base_seed, subdirectory, replicate, attempt) rather than from a single global stream,
    so a replicate is reproducible on its own, independently of how many were drawn before it.

    Redraws while any event is left without a single occurrence, up to max_redraws times.

    Returns the drawn row indices, the per-row draw counts, the resulting event counts, the seed
    entropy that produced them and the number of redraws that were needed.
    """

    # get n to draw and encode subdir name (cancer type) as 32bit number
    n_rows = states_values.shape[0]
    type_key = crc32(subdir_name.encode())

    # attempt to draw a number of times
    for attempt in range(max_redraws + 1):

        # derive this attempt's generator and draw the resample. src/bootstrap_simulations.py
        # derives its simulation seeds from the same quantities in the same order (without the
        # attempt, which only exists here) - changing either entropy list orphans the replicates
        # already drawn with it, so the two are kept in step by hand rather than shared in code
        entropy = [base_seed, type_key, rep, attempt]
        rng = np.random.default_rng(np.random.SeedSequence(entropy))
        idx = rng.integers(0, n_rows, size=n_rows)

        # count how often each original row was drawn, then get the event counts from the counts
        # directly, which avoids materialising the resampled matrix just to count the sum per event
        counts = np.bincount(idx, minlength=n_rows)
        event_counts = counts @ states_values

        # accept as soon as every event still occurs at least once
        if event_counts.min() > 0:
            return idx, counts, event_counts, entropy, attempt

    raise RuntimeError(
        f"could not draw a resample keeping all events for replicate {rep} in '{subdir_name}' "
        f"within {max_redraws} redraws - this should be practically impossible, check the data"
    )


# fix the manifest column order, so the file stays readable and stable across runs
manifest_cols = [
    "rep", "subdir", "base_seed", "type_key", "seed_entropy", "n_redraws",
    "n_rows", "n_unique_ids", "n_unique_states", "min_event_count",
    "lam", "lam_source", "penalty", "device", "cuda", "round_result", "maxit", "reltol",
    "score", "nit", "status", "converged", "message", "runtime_s", "mhn_version",
]

####################################################################################################

##### draw resamples and train one oMHN per replicate
####################################################################################################

# collect one line per subdirectory for the closing report
run_summary = []

# iterate over subdirectories
for subdir in subdirs:

    # load training data and lambda, skipping subdirs without the required files
    loaded = load_training_inputs(subdir)
    if loaded is None:
        continue
    states, lam = loaded

    # get events and their n
    events = list(states.columns)
    n_events = len(events)
    n_rows = len(states)

    # pull states into a numpy view once
    states_values = states.to_numpy(dtype=np.int32, copy=False)

    # prepare the output directories
    out_dir = subdir / out_reldir
    theta_dir = out_dir / "theta"
    resample_dir = out_dir / "resamples"
    theta_dir.mkdir(parents=True, exist_ok=True)
    resample_dir.mkdir(parents=True, exist_ok=True)

    print(
        f"\n{subdir.name}: {n_rows} training cases, {n_events} events, "
        f"lambda {lam:.6g} (lambda*n = {lam * n_rows:.4g}), {n_boot} replicates",
        flush=True,
    )

    # collect one row of metadata per replicate
    manifest = []

    # note when this subdirectory started
    subdir_start = time.time()

    # iterate over replicates
    for rep in tqdm(
        range(1, n_boot + 1),
        total=n_boot,
        desc=f"Training bootstrap replicates for subdirectory {subdir.name}",
    ):

        # build this replicate's output paths
        theta_path = theta_dir / f"theta_b{rep:03d}.csv"
        resample_path = resample_dir / f"resample_b{rep:03d}.csv"

        # draw the resample and assemble the resampled data, keeping the original event order
        rep_start = time.time()
        idx, counts, event_counts, entropy, n_redraws = draw_resample(
            states_values, subdir.name, rep
        )
        boot_values = states_values[idx]
        boot_states = pd.DataFrame(boot_values, columns=events)

        # train on the resample with the lambda of the main run, from the default initialisation
        oMHN_opt = oMHNOptimizer()
        oMHN_opt.load_data_matrix(boot_states)
        oMHN_opt.set_penalty(oMHN_opt.Penalty.SYM_SPARSE)
        oMHN_opt.set_device(oMHN_opt.Device.AUTO)
        oMHN_opt.train(lam=lam, round_result=True)
        runtime_s = time.time() - rep_start

        # write theta (the metadata json next to it is written by save() itself) and the resample,
        # the latter recording which cases were drawn how often
        oMHN_opt.result.save(filename=theta_path.as_posix())
        drawn = counts > 0
        pd.DataFrame(
            {"sample_id": states.index[drawn], "count": counts[drawn]}
        ).to_csv(resample_path, index=False)

        # store this replicate's metadata
        meta = oMHN_opt.result.meta
        manifest.append({
            "rep": rep,
            "subdir": subdir.name,
            "base_seed": base_seed,
            "type_key": crc32(subdir.name.encode()),
            "seed_entropy": "|".join(str(e) for e in entropy),
            "n_redraws": n_redraws,
            "n_rows": int(counts.sum()),
            "n_unique_ids": int(drawn.sum()),
            "n_unique_states": int(np.unique(boot_values, axis=0).shape[0]),
            "min_event_count": int(event_counts.min()),
            "lam": lam,
            "lam_source": meta_relpath,
            "penalty": "SYM_SPARSE",
            "device": "AUTO",
            "cuda": cuda_ok,
            "round_result": True,
            "maxit": meta["maxit"],
            "reltol": meta["reltol"],
            "score": meta["score"],
            "nit": meta["nit"],
            "status": meta["status"],
            "converged": meta["status"] == 0,
            "message": meta["message"],
            "runtime_s": runtime_s,
            "mhn_version": mhn.__version__,
        })

        # rewrite the manifest after every replicate
        pd.DataFrame(manifest)[manifest_cols].to_csv(out_dir / "manifest.csv", index=False)

    # report this subdirectory as done
    manifest_df = pd.DataFrame(manifest)[manifest_cols]
    n_failed = int((~manifest_df["converged"]).sum())
    n_redrawn = int((manifest_df["n_redraws"] > 0).sum())
    run_summary.append((subdir.name, len(manifest_df), n_failed, n_redrawn))
    print(
        f"finished subdirectory {subdir.name} in {(time.time() - subdir_start) / 3600:.2f} h: "
        f"{len(manifest_df)} replicates, {n_failed} not converged, {n_redrawn} redrawn, "
        f"wrote {out_dir / 'manifest.csv'}",
        flush=True,
    )

####################################################################################################

##### report across all subdirectories
####################################################################################################

print("\nbootstrap training done", flush=True)
for name, n_reps, n_failed, n_redrawn in run_summary:
    print(f"  {name:10s} {n_reps:4d} replicates, {n_failed:3d} not converged, {n_redrawn:3d} redrawn", flush=True)

# non-convergence is rare and the downstream scripts guard against it, so it is only reported here
total_failed = sum(entry[2] for entry in run_summary)
if total_failed:
    print(
        f"\nwarning: {total_failed} replicates did not converge - check the status and message "
        f"columns of the manifests before using them",
        flush=True,
    )

####################################################################################################

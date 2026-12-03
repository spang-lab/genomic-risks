# this script trains an oMHN model on one dataset
# for hyperparameter and CV choices, see below

##### set up environment
####################################################################################################

# load general libraries
import pandas as pd
import numpy as np
from pathlib import Path

# load mhn 
import mhn
from mhn.optimizers import oMHNOptimizer, cMHNOptimizer
from mhn.training import penalties_omhn

# print CUDA status to console
cuda_status = mhn.cuda_available()
print(cuda_status)

# set subdir path
out_dir = (Path(__file__).resolve().parents[2] / "results" / "breast" / "training")
print(out_dir)
if not out_dir.is_dir():
    raise NotADirectoryError(f"Directory does not exist: {out_dir}")

# load input events
input_fn = 'events.csv'
input_path = (out_dir / input_fn).as_posix()
input = pd.read_csv(input_path, index_col=0)

# remove cases flagged for training exclusion due to high number of active events
input = input[input["training_include"]]

# remove flagging column and check df if compatible with mhn
input = input.drop(columns="training_include")
input = input.apply(pd.to_numeric, errors="coerce")
is_numeric = input.notna().all().all()
is_binary = input.isin([0, 1]).all().all()
if not (is_numeric and is_binary):
    raise ValueError("events.csv is not fully numeric 0/1 data without missing values (after dropping training_include col).")

# set seed for CV reproducibility
mhn.set_seed(252)

####################################################################################################

##### choose training parameters
####################################################################################################

# choose oMHN as model
oMHN_opt = oMHNOptimizer()
oMHN_opt.load_data_matrix(input)

# set penalty form to sym_sparse
oMHN_opt.set_penalty(oMHN_opt.Penalty.SYM_SPARSE)

# set device to auto (mhn auto-detects better option)
oMHN_opt.set_device(oMHN_opt.Device.AUTO)

# set lambda range for CV
lambda_min = 0.5/len(input)
lambda_max = 50/len(input)

# set CV params - number of steps and folds
n_cv_steps = 11
n_cv_folds = 5

####################################################################################################

##### perform CV
####################################################################################################

opt_lambda, lambda_scores_df = oMHN_opt.lambda_from_cv(
    lambda_min=lambda_min, lambda_max=lambda_max, steps=n_cv_steps, nfolds=n_cv_folds, show_progressbar=True, return_lambda_scores=True, pick_1se=True)

####################################################################################################

##### train final oMHN with optimised lambda
####################################################################################################

oMHN_opt.train(lam=opt_lambda)

####################################################################################################

##### write to files
####################################################################################################

# define paths
theta_fn = "theta_sym_1se.csv"
theta_path = (out_dir / theta_fn).as_posix()
scores_fn = "lambda_scores_sym.csv"
scores_path = (out_dir / scores_fn).as_posix()

# write to files
oMHN_opt.result.save(filename=theta_path)
lambda_scores_df.to_csv(scores_path, index=False)

####################################################################################################

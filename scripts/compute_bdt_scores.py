#!/usr/bin/env python3
"""
Preprocess ntuples to add XGBoost BDT scores using PyROOT.

Usage:

Single-file mode:
    python3 scripts/compute_bdt_scores.py input.root output.root 

Batch mode:
    python3 scripts/compute_bdt_scores.py

Batch mode reads `files_to_process_nueBNB.txt` and writes the created output file
paths to `files_to_process_nueBNB_bdt.txt`.

Expected `files_to_process_nueBNB.txt` formats per line:
    input.root file_type horn_current
    input.root file_type horn_current output.root

Blank lines and lines starting with # are ignored.

This script:
1. Loads FHC and RHC XGBoost BDT models (.model files)
2. Extracts the 13 input variables from the Pandora tree
3. Computes BDT scores for each event
4. Writes a new ROOT file containing:
   - The Pandora tree with a new 'bdt_score' branch
   - The three WireCell trees, unchanged
   All directory structure is preserved. TTree.CloneTree() is used throughout,
   so all branch types (including nested-jagged) are handled natively by ROOT.
"""

import sys
import array
import argparse
from pathlib import Path

import numpy as np
import xgboost as xgb
import ROOT
import pickle
import os

# Suppress ROOT info/warning banners; keep errors.
ROOT.gROOT.SetBatch(True)
ROOT.gErrorIgnoreLevel = ROOT.kError

REPO_DIR = Path(__file__).resolve().parent.parent



# ---------------------------------------------------------------------------
# Sentinel / bad-value cleaning
# Mirrors the notebook's replace_bad_with_nan() logic exactly:
#   1. +-inf        -> NaN
#   2. |x| > 0.1 * float32_max (~3.4e37) -> NaN   (float32 overflow junk)
#   3. |x| >= 9999  -> NaN                         (explicit reco-fail sentinels)
#   4. x == -1      -> NaN   (only for features in _SENTINEL_MINUS1_FEATURES,
#                             where -1 is physically impossible, e.g. distances)
# ---------------------------------------------------------------------------
_SENTINEL_THRESHOLD = 9999.0
_FLOAT32_OVERFLOW_THRESHOLD = 0.1 * np.finfo(np.float32).max  # ~3.4e37

# Features for which -1 is a reco-failure sentinel, not a valid value.
_SENTINEL_MINUS1_FEATURES = {"trkshrhitdist2"}

# Features that are simple per-event scalars (not vector-indexed).
_SCALAR_FEATURES = {
    "shr_tkfit_dedx_Y",
    "shr_tkfit_gap10_dedx_Y",
    "shr_tkfit_2cm_dedx_Y",
    "shrmoliereavg",
    "tksh_distance",
    "shr_score",
    "tksh_angle",
    "trkshrhitdist2",
    "hits_ratio",
    "secondshower_Y_nhit",
    "secondshower_Y_vtxdist",
    "secondshower_Y_dot",
    "CosmicIPAll3D",
    "CosmicDirAll3D",
    "secondshower_V_nhit",
    "secondshower_V_vtxdist",
    "secondshower_V_dot",
    "secondshower_U_nhit",
    "secondshower_U_vtxdist",
    "secondshower_U_dot",
    "shr_tkfit_2cm_dedx_U",
    "shr_tkfit_2cm_dedx_V",
    "shr_tkfit_2cm_dedx_Y",
    "shr_tkfit_gap10_dedx_U",
    "shr_tkfit_gap10_dedx_V",
    "shr_tkfit_gap10_dedx_Y",
    "shrMCSMom",
    "DeltaRMS2h",
    "shrPCA1CMed_5cm",
    "CylFrac2h_1cm",





}

# Features indexed by shr_id (leading shower) rather than trk_id (leading track).
# Mirrors the notebook's compute_pfng2shrfrac / compute_pfng2shravrg functions
# which use shr_id - 1 as the index.
_SHR_INDEXED_FEATURES = {
    "pfng2shrfrac",
    "pfng2shravrg",
  #  "subcluster",
}



def _clean_features(features: np.ndarray, feature_order: list) -> np.ndarray:
    """
    Replace sentinel values, +-inf, and float32 overflows with NaN in-place,
    using the same rules as the notebook's replace_bad_with_nan().

    Parameters
    ----------
    features     : float32 array of shape (n_events, n_features)
    feature_order: list of feature name strings, one per column

    Returns
    -------
    The same array with bad values replaced by NaN.
    """
    for col_i, fname in enumerate(feature_order):
        col = features[:, col_i]

        # 1. +-inf -> NaN
        col = np.where(np.isinf(col), np.nan, col)

        # 2. float32 overflow-scale junk -> NaN
        col = np.where(np.abs(col) > _FLOAT32_OVERFLOW_THRESHOLD, np.nan, col)

        # 3. explicit reco-fail sentinels -> NaN
        col = np.where(np.abs(col) >= _SENTINEL_THRESHOLD, np.nan, col)

        # 4. -1 sentinel for specific features -> NaN
        if fname in _SENTINEL_MINUS1_FEATURES:
            col = np.where(col == -1.0, np.nan, col)

        features[:, col_i] = col

    return features


# ---------------------------------------------------------------------------
# Model loading
# ---------------------------------------------------------------------------

def load_models(configs_dir=None):
    """Load FHC and RHC XGBoost Booster models from disk."""
    if configs_dir is None:
        configs_dir = REPO_DIR / "configs" / "bdt"
    configs_dir = Path(configs_dir)
    if not configs_dir.is_absolute():
        configs_dir = REPO_DIR / configs_dir

    ZP_path = configs_dir / "booster_bkg_0304_extnumi_vx.pickle"
    nonpi0_path = configs_dir / "booster_nonpi0_0304_extnumi.pickle"
    pi0_path = configs_dir / "booster_pi0_0304_extnumi.pickle"
    print (ZP_path, " ",nonpi0_path, " ",pi0_path)

    for p in (pi0_path, nonpi0_path,ZP_path):
        if not p.exists():
            raise FileNotFoundError(f"Model not found: {p}")

    print(f"Loading pi0 model: {pi0_path}")
  #  pi0 = xgb.Booster()
   # print(f"about to apply load_model: {pi0_path}")
   # pi0.load_model(str(pi0_path))
    with open(str(pi0_path), "rb") as booster_file:
        pi0 = pickle.load(booster_file)

    print(f"Loading nonpi0 model: {nonpi0_path}")
    #nonpi0 = xgb.Booster()
   # nonpi0.load_model(str(nonpi0_path))
    with open(str(nonpi0_path), "rb") as booster_file:
        nonpi0 = pickle.load(booster_file)

    print(f"Loading ZP model: {ZP_path}")
   # ZP = xgb.Booster()
   # ZP.load_model(str(ZP_path))
    with open(str(ZP_path), "rb") as booster_file:
        ZP = pickle.load(booster_file)

    return pi0, nonpi0, ZP


# ---------------------------------------------------------------------------
# Feature extraction
# ---------------------------------------------------------------------------

def _resolve_branch(tree, base_name):
    """
    Return the actual branch name in *tree*, trying plain name then
    the 'pandora_' prefix. Raises KeyError if neither exists.
    """
    if tree.GetBranch(base_name):
        return base_name
    prefixed = f"pandora_{base_name}"
    if tree.GetBranch(prefixed):
        return prefixed
    raise KeyError(
        f"Required branch not found: '{base_name}' (also tried '{prefixed}')"
    )


def _as_float32(value):
    """Safely cast a scalar or 0-d array-like to Python float."""
    try:
        return float(value)
    except TypeError:
        return float(np.asarray(value).flat[0])


def extract_bdt_features(tree, feature_order, max_events=None):
    """
    Extract BDT input features from a PyROOT TTree.

    Uses ROOT.RDataFrame.AsNumpy() for bulk extraction, then applies
    track-index and shower-index logic for vector branches.

    Indexing rules (matching the notebook exactly):
      - trk_id is one-based; trk_id=0 means no leading track -> NaN
      - shr_id is one-based; shr_id=0 means no leading shower -> NaN
      - pfng2hipfrac, pfng2hipavrg -> indexed by trk_id - 1
      - pfng2shrfrac, pfng2shravrg -> indexed by shr_id - 1
      - scalar features             -> read directly, no indexing
      - subcluster                  -> shrsubclusters0 + 1 + 2

    Returns
    -------
    np.ndarray of shape (n_events, n_features), dtype float32
    """
    aux_names = [
        "shrsubclusters0", "shrsubclusters1", "shrsubclusters2",
        "trk_id", "shr_id", "shr_tkfit_nhits_U", "shr_tkfit_nhits_Y","shr_tkfit_nhits_V","secondshower_Y_dir","secondshower_U_dir"
,"secondshower_V_dir" ,"shr_tkfit_npointsvalid","shr_tkfit_npoints", "shrclusdir2","shrclusdir1","shrclusdir0","trk_llr_pid_score_v","pfpplanesubclusters_U","pfpplanesubclusters_V","pfpplanesubclusters_Y","run","sub","evt", "shr_tkfit_dedx_U", "shr_tkfit_dedx_Y","shr_tkfit_dedx_V"]

    all_base = []
    seen = set()
    for name in feature_order:
        if name != "subcluster" and name != "trkpid" and name != "trkfit" and name != "shr_tkfit_dedx_max" and name != "anglediff_U" and name != "anglediff_V" and name != "anglediff_Y" and name not in seen:
            all_base.append(name)
            seen.add(name)
    for name in aux_names:
        if name not in seen:
            all_base.append(name)
            seen.add(name)

    branch_map = {name: _resolve_branch(tree, name) for name in all_base}
    actual_branches = list(branch_map.values())

    rdf = ROOT.RDataFrame(tree)
    if max_events is not None:
        rdf = rdf.Range(int(max_events))

    print(f"  Reading {len(actual_branches)} branches with RDataFrame ...")
    np_dict = rdf.AsNumpy(columns=actual_branches)

    n_events = len(np_dict[branch_map["trk_id"]])
    if n_events == 0:
        raise ValueError("No events found while extracting features.")

    # trk_id: one-based, 0 = no leading track -> trk_idx = -1 (sentinel)
    raw_trk = np_dict[branch_map["trk_id"]]
    if hasattr(raw_trk[0], "__len__"):
        trk_idx = np.array(
            [int(v[0]) - 1 if len(v) > 0 else -1 for v in raw_trk],
            dtype=int,
        )
    else:
        trk_idx = raw_trk.astype(int) - 1
    # Do NOT clip -- leave -1 as sentinel for "no leading track".

    # shr_id: one-based, 0 = no leading shower -> shr_idx = -1 (sentinel)
    raw_shr = np_dict[branch_map["shr_id"]]
    if hasattr(raw_shr[0], "__len__"):
        shr_idx = np.array(
            [int(v[0]) - 1 if len(v) > 0 else -1 for v in raw_shr],
            dtype=int,
        )
    else:
        shr_idx = raw_shr.astype(int) - 1
    # Do NOT clip -- leave -1 as sentinel for "no leading shower".

    sub0 = np.asarray(np_dict[branch_map["shrsubclusters0"]], dtype=int)
    sub1 = np.asarray(np_dict[branch_map["shrsubclusters1"]], dtype=int)
    sub2 = np.asarray(np_dict[branch_map["shrsubclusters2"]], dtype=int)
    subcluster = sub0 + sub1 + sub2
    #for i in range(20):
       #print("subcluster0 ",sub0[i])
    pfpplanesubclusters_U = np_dict[branch_map["pfpplanesubclusters_U"]]
    pfpplanesubclusters_V = np_dict[branch_map["pfpplanesubclusters_V"]]
    pfpplanesubclusters_Y = np_dict[branch_map["pfpplanesubclusters_Y"]]

    shr_tkfit_nhits_U = np.asarray(np_dict[branch_map["shr_tkfit_nhits_U"]], dtype=int)
    shr_tkfit_nhits_V = np.asarray(np_dict[branch_map["shr_tkfit_nhits_V"]], dtype=int)
    shr_tkfit_nhits_Y = np.asarray(np_dict[branch_map["shr_tkfit_nhits_Y"]], dtype=int)
    shr_tkfit_dedx_U = np.asarray(np_dict[branch_map["shr_tkfit_dedx_U"]], dtype=np.float32)
    shr_tkfit_dedx_Y = np.asarray(np_dict[branch_map["shr_tkfit_dedx_Y"]], dtype=np.float32)
    shr_tkfit_dedx_V = np.asarray(np_dict[branch_map["shr_tkfit_dedx_V"]], dtype=np.float32)

    subrun = np.asarray(np_dict[branch_map["sub"]], dtype=int)
    runnb = np.asarray(np_dict[branch_map["run"]], dtype=int)
    eventID = np.asarray(np_dict[branch_map["evt"]], dtype=int)


    npointsvalid = np.asarray(np_dict[branch_map["shr_tkfit_npointsvalid"]], dtype=np.float32)
    npoints = np.asarray(np_dict[branch_map["shr_tkfit_npoints"]], dtype=np.float32)
    trkfit = npointsvalid/npoints
    anglediff_Y = np.abs((np.asarray(np_dict[branch_map["secondshower_Y_dir"]], dtype=np.float32)) - (np.asarray(np_dict[branch_map["shrclusdir2"]], dtype=np.float32)))
    anglediff_U = np.abs((np.asarray(np_dict[branch_map["secondshower_U_dir"]], dtype=np.float32)) - (np.asarray(np_dict[branch_map["shrclusdir0"]], dtype=np.float32)))
    anglediff_V = np.abs((np.asarray(np_dict[branch_map["secondshower_V_dir"]], dtype=np.float32)) - (np.asarray(np_dict[branch_map["shrclusdir1"]], dtype=np.float32)))

    trk_llr_pid_score_v = np_dict[branch_map["trk_llr_pid_score_v"]]

    features = np.zeros((n_events, len(feature_order)), dtype=np.float32)

    for col_i, fname in enumerate(feature_order):
        print("fname ",fname)
        if fname == "subcluster":
            features[:, col_i] = subcluster
            #print("subcluster ", subcluster)
            continue
        if fname == "trkfit":
            features[:, col_i] = trkfit
            #print("trkfit ", trkfit)
            continue
        if fname == "anglediff_Y":
            features[:, col_i] = anglediff_Y
           # print("anglediff_Y ", anglediff_Y)
            continue
        if fname == "anglediff_U":
            features[:, col_i] = anglediff_U
            continue
        if fname == "anglediff_V":
            features[:, col_i] = anglediff_V
            continue
        if fname == "shr_tkfit_dedx_max":
            for j in range(n_events):
                max_shr_tkfit_dedx = shr_tkfit_dedx_Y[j]
                if shr_tkfit_nhits_U[j] > shr_tkfit_nhits_Y[j]:
                    max_shr_tkfit_dedx = shr_tkfit_dedx_U[j]
                if shr_tkfit_nhits_V[j] > shr_tkfit_nhits_Y[j] and shr_tkfit_nhits_V[j] > shr_tkfit_nhits_U[j] :
                    max_shr_tkfit_dedx = shr_tkfit_dedx_V[j]
                if j<25:
                    print("run ",runnb[j]," subrun ",subrun[j]," evt ",eventID[j], " max_shr_tkfit_nhits ",max_shr_tkfit_dedx)
                features[j,col_i] = max_shr_tkfit_dedx
            continue

        if fname == "trkpid":
            print("get the right branch for trkpid")
            actual = branch_map["trk_llr_pid_score_v"]
        else:
            actual = branch_map[fname]
        arr = np_dict[actual]

        if fname in _SCALAR_FEATURES:
            features[:, col_i] = np.asarray(arr, dtype=np.float32)
        else:
            col = np.zeros(n_events, dtype=np.float32)
            for j, v in enumerate(arr):
                # Choose the correct index for this feature:
                #   shower features -> shr_id - 1
                #   track features  -> trk_id - 1
                if fname in _SHR_INDEXED_FEATURES:
                    py_idx = int(shr_idx[j])
                else:
                    py_idx = int(trk_idx[j])

                # -1 means no leading track/shower -> NaN (missing value for XGBoost)
               # if fname == "trkpid":
              #      v = trk_llr_pid_score_v
             #       print ("len of trkpid array ",len(v))
                if py_idx < 0:
                    col[j] = np.nan
                elif hasattr(v, "__len__"):
                    if len(v) > py_idx:
                      #  print("len(v) > py_idx ")
                     #   print("len(v) ",len(v), " py_idx ",py_idx)
                     #   print("j= ",j)
                        col[j] = _as_float32(v[py_idx])
                      #  if fname == "trkpid":
                        #    print(j," ",col[j])
                    #    print ("done with len(v) > py_idx  loop")
                    elif len(v) > 0:
                        print("len(v) > 0 ",fname)
                        col[j] = _as_float32(v[0])
                else:
                   # print("in the else, no len for v, ",fname)
                  #  if fname == "subcluster":
                      #  print("in loop subcluster")
                      #  subc0 = (pfpplanesubclusters_U[py_idx]) 
                      #  subc1 = (pfpplanesubclusters_V[py_idx])
                      #  subc2 = (pfpplanesubclusters_Y[py_idx])
                      #  print("subc0", subc0)
                      #  sub = subc0+subc1+subc2
                      #  print("sub", sub)
                       # col[j] =sub[py_idx]
                   # else:
                    col[j] = _as_float32(v)
            features[:, col_i] = col

    print("features shape ",features.shape)

    return features


# ---------------------------------------------------------------------------
# Tree discovery
# ---------------------------------------------------------------------------

def find_pandora_tree(tfile):
    """
    Locate the Pandora / NeutrinoSelectionFilter tree in *tfile*.

    Tries the canonical path first. Some DetVar productions ("merge_det_..."
    files) instead store every tree twice, suffixed "_cv" (a paired
    central-value subset) and "_det" (the actual variation sample) -- for
    those we explicitly prefer "_det", since this analysis gets its detVar
    CV from the standalone detVarCV sample instead (see
    SystematicsCalculator.cxx, where the alternate-CV logic is gated on
    `!useNuMI`). Falls back to walking all TTrees and picking the one with
    the most required branches only if neither convention matches.

    Returns
    -------
    (path_str, TTree object, suffix_str)
    suffix_str is "_det" for merged-production files, "" otherwise. Sibling
    trees ending in this suffix should be kept (and renamed by stripping the
    suffix); their "_cv" counterparts should be dropped.
    """
    preferred = "nuselection/NeutrinoSelectionFilter"
    obj = tfile.Get(preferred)
    if obj and obj.InheritsFrom("TTree"):
        print(f"  Found Pandora tree at canonical path: {preferred}")
        return preferred, obj, ""

    det_path = preferred + "_det"
    obj = tfile.Get(det_path)
    if obj and obj.InheritsFrom("TTree"):
        print(f"  Found Pandora tree at merged-DetVar path: {det_path}")
        print(f"  (dropping paired '_cv' trees; using standalone detVarCV "
              f"sample for the CV instead)")
        return det_path, obj, "_det"

    required = {
        "shr_tkfit_dedx_Y",
        "shrmoliereavg",
        "tksh_distance",
        "trk_id",
        "shrsubclusters0",
    }

    best_path, best_tree, best_count = None, None, -1

    def walk(directory, prefix=""):
        nonlocal best_path, best_tree, best_count
        for key in directory.GetListOfKeys():
            name = key.GetName()
            classname = key.GetClassName()
            full = f"{prefix}/{name}" if prefix else name
            if classname.startswith("TTree"):
                t = key.ReadObj()
                branches = {b.GetName() for b in t.GetListOfBranches()}
                count = sum(
                    1 for r in required
                    if r in branches or f"pandora_{r}" in branches
                )
                if count > best_count:
                    best_count = count
                    best_path = full
                    best_tree = t
            elif classname.startswith("TDirectory"):
                walk(key.ReadObj(), full)

    walk(tfile)

    if best_path is None or best_count < len(required):
        raise ValueError(
            f"Could not find a TTree with all required Pandora branches. "
            f"Best: '{best_path}' ({best_count}/{len(required)} branches found)."
        )

    print(f"  Found Pandora tree (auto-detected): {best_path}")
    return best_path, best_tree, ""


# ---------------------------------------------------------------------------
# Output file helpers
# ---------------------------------------------------------------------------

def _get_or_mkdir(tfile, dir_path):
    """
    Navigate (or create) nested sub-directories inside *tfile*, returning
    the deepest TDirectory. An empty dir_path returns *tfile* itself.
    """
    current = tfile
    for part in dir_path.split("/"):
        if not part:
            continue
        existing = current.Get(part)
        if existing and existing.InheritsFrom("TDirectory"):
            current = existing
        else:
            new_dir = current.mkdir(part)
            if not new_dir:
                raise RuntimeError(
                    f"Failed to mkdir '{part}' inside {current.GetPath()}"
                )
            current = new_dir
    return current


def copy_tree_with_score(src_dir, tree_path, dst_dir, pi0score=None, nonpi0score = None, ZPscore=None, max_events=None,
                          output_name=None):
    """
    Clone a TTree from src_dir into dst_dir, optionally renaming it to
    *output_name* (used to strip a merged-production "_det" suffix so the
    output file uses the canonical tree name expected downstream).

    dst_dir is already the correct directory -- do NOT recreate paths here.
    """
    tree_name = tree_path.split("/")[-1]
    if output_name is None:
        output_name = tree_name

    src_tree = src_dir.Get(tree_name)
    if not src_tree or not src_tree.InheritsFrom("TTree"):
        raise ValueError(f"TTree not found: '{tree_path}'")

    dst_dir.cd()

    # Case 1: no BDT score -> direct clone
    if pi0score is None and nonpi0score is None and ZPscore is None:
        n_clone = -1 if max_events is None else int(max_events)
        clone = src_tree.CloneTree(n_clone)
        if clone is None:
            raise RuntimeError(f"CloneTree failed for '{tree_path}'")
        if output_name != tree_name:
            clone.SetName(output_name)
        clone.Write("", ROOT.TObject.kOverwrite)
        print(f"  Copied: {tree_path} -> {output_name} ({clone.GetEntries()} entries)")
        return clone

    # Case 2: add BDT score
    n_entries = src_tree.GetEntries() if max_events is None else min(
        int(max_events),
        int(src_tree.GetEntries()),
    )

    clone = src_tree.CloneTree(0)
    if clone is None:
        raise RuntimeError(f"CloneTree failed for '{tree_path}'")
    if output_name != tree_name:
        clone.SetName(output_name)

    bdt_val_pi0 = array.array("f", [0.0])
    bdt_val_nonpi0 = array.array("f", [0.0])
    bdt_val_ZP = array.array("f", [0.0])
    clone.Branch("pi0_score", bdt_val_pi0, "pi0_score/F")
    clone.Branch("nonpi0_score", bdt_val_nonpi0, "nonpi0_score/F")
    clone.Branch("bkg_score", bdt_val_ZP, "bkg_score/F")

## should not that be [i] instead of [0] ????
    for i in range(n_entries):
        src_tree.GetEntry(i)
        bdt_val_pi0[0] = float(pi0score[i]) if i < len(pi0score) else 0.0  
        bdt_val_nonpi0[0] = float(nonpi0score[i]) if i < len(nonpi0score) else 0.0 
        bdt_val_ZP[0] = float(ZPscore[i]) if i < len(ZPscore) else 0.0 
        clone.Fill()

        if i > 0 and i % 10000 == 0:
            print(f"  Filled {i} entries in {tree_path}")

    clone.Write("", ROOT.TObject.kOverwrite)
    print(f"  Copied: {tree_path} -> {output_name} (+ bdt_score)")
    return clone


def _copy_object_recursive(src_dir, dst_dir, target_tree_path, pi0score,nonpi0score,ZPscore, max_events,
                            suffix="", current_path=""):
    """
    Recursively copy only the Pandora and WireCell parts of the file.

    Rules:
      - keep only top-level directories: nuselection, wcpselection
      - inside those, copy all TTrees except wcpselection/T_spacepoints
      - add bdt_score only to the Pandora tree
      - drop everything else
      - if *suffix* is non-empty (merged CV/DetVar production files, see
        find_pandora_tree), only trees ending in *suffix* are kept, renamed
        by stripping the suffix; their paired "_cv" siblings are dropped.
    """
    for key in src_dir.GetListOfKeys():
        obj = key.ReadObj()
        name = obj.GetName()
        class_name = obj.ClassName() if hasattr(obj, 'ClassName') else type(obj).__name__
        full_path = f"{current_path}/{name}" if current_path else name

        print(f"[DEBUG] Found object: {full_path} (type: {class_name})")

        # Keep only desired top-level directories
        if current_path == "" and obj.InheritsFrom("TDirectory"):
            if name not in {"nuselection"}:
                print(f"[DEBUG] Skipping top-level directory: {name}")
                continue

        if obj.InheritsFrom("TDirectory"):
            existing = dst_dir.Get(name)
            if existing and existing.InheritsFrom("TDirectory"):
                out_subdir = existing
            else:
                out_subdir = dst_dir.mkdir(name)
                if not out_subdir:
                    raise RuntimeError(
                        f"Failed to mkdir '{name}' inside {dst_dir.GetPath()}"
                    )

            _copy_object_recursive(
                obj,
                out_subdir,
                target_tree_path=target_tree_path,
                pi0score=pi0score,
                nonpi0score=nonpi0score,
                ZPscore=ZPscore,
                max_events=max_events,
                suffix=suffix,
                current_path=full_path,
            )

        elif obj.InheritsFrom("TTree"):
            out_name = name
            if suffix:
                if name.endswith("_cv"):
                    print(f"[DEBUG] Dropping paired-CV tree (standalone "
                          f"detVarCV sample supplies the CV instead): {full_path}")
                    continue
                if name.endswith(suffix):
                    out_name = name[: -len(suffix)]
                else:
                    print(f"[DEBUG] Warning: '{full_path}' has neither "
                          f"'{suffix}' nor '_cv' suffix; copying unchanged")

            # Skip specific tree (compare against the *renamed* output path)
            out_full_path = f"{current_path}/{out_name}" if current_path else out_name

            try:
                if full_path == target_tree_path:
                    copy_tree_with_score(
                        src_dir,
                        full_path,
                        dst_dir,
                        pi0score=pi0score,
                        nonpi0score=nonpi0score,
                        ZPscore=ZPscore,
                        max_events=max_events,
                        output_name=out_name,
                    )
                else:
                    copy_tree_with_score(
                        src_dir,
                        full_path,
                        dst_dir,
                        pi0score=None,
                        nonpi0score=None,
                        ZPscore=None,
                        max_events=max_events,
                        output_name=out_name,
                    )
            except ValueError as e:
                print(f"[DEBUG] Warning: {e}")

        else:
            print(f"[DEBUG] Skipping non-tree object: {full_path}")


# ---------------------------------------------------------------------------
# File list parsing and batch mode
# ---------------------------------------------------------------------------

_DEFAULT_BDT_OUTPUT_DIR = Path("/exp/uboone/data/users/lmellet/Samples_ratio_AllUniv/withBDT/")


def _resolve_path_maybe_relative(path_str, base_dir):
    p = Path(path_str)
    if p.is_absolute():
        return p
    return (base_dir / p).resolve()


def _default_bdt_output_file(input_file):
    """
    Given an input file path, return the default output file path in the BDT output directory.
    """
    input_file = Path(input_file)
    out_name = f"{input_file.stem}_bdt.root"
    return _DEFAULT_BDT_OUTPUT_DIR / out_name


def read_files_to_process_nueBNB(list_path):
    """
    Read files_to_process_nueBNB.txt.

    Supported line formats:
        input.root file_type horn_current
        input.root file_type horn_current output.root

    Returns a list of dicts with keys:
        input_file, file_type, output_file
    """
    list_path = Path(list_path)
    if not list_path.exists():
        raise FileNotFoundError(f"File list not found: {list_path}")

    base_dir = list_path.parent
    entries = []

    with list_path.open("r", encoding="utf-8") as f:
        for lineno, raw_line in enumerate(f, start=1):
            line = raw_line.split("#", 1)[0].strip()
            if not line:
                continue

            parts = line.replace(",", " ").split()
            if len(parts) < 2:
                raise ValueError(
                    f"{list_path}:{lineno}: expected at least "
                    f"'input.root file_type '"
                )

            input_file = _resolve_path_maybe_relative(parts[0], base_dir)
            file_type = parts[1]


            if len(parts) >= 3:
                output_file = _resolve_path_maybe_relative(parts[2], base_dir)
            else:
                output_file = _default_bdt_output_file(input_file)

            entries.append(
                {
                    "input_file": input_file,
                    "file_type": file_type,
                    "output_file": output_file,
                }
            )

    if not entries:
        raise ValueError(f"No usable entries found in {list_path}")

    return entries


def _output_already_processed(output_file):
    """
    Return True if output_file already contains a complete, valid BDT-scored
    Pandora tree (i.e. a previous run finished it successfully).

    Used to make batch mode resumable: if one entry in files_to_process_nueBNB.txt
    has a bad path and kills the run, re-running should skip everything that
    already succeeded rather than reprocessing it from scratch.
    """
    output_file = Path(output_file)
    if not output_file.exists() or output_file.stat().st_size == 0:
        return False

    tfile = ROOT.TFile.Open(str(output_file), "READ")
    try:
        if not tfile or tfile.IsZombie():
            return False
        try:
            _, tree, _ = find_pandora_tree(tfile)
        except (ValueError, KeyError):
            return False
        return bool(tree.GetBranch("bdt_score")) and tree.GetEntries() > 0
    finally:
        try:
            tfile.Close()
        except Exception:
            pass


def process_batch(
    files_list="files_to_process_nueBNB.txt",
    written_list="files_to_process_nueBNB_bdt.txt",
    max_events=None,
    config_dir=None,
):
    """
    Process every file listed in files_to_process_nueBNB.txt and write the output
    filenames to files_to_process_nueBNB_bdt.txt as:

        output.root file_type horn_current

    Entries whose output file already exists and is complete (see
    _output_already_processed) are skipped, so a failed/interrupted batch
    run can simply be re-run to pick up where it left off.
    """
    entries = read_files_to_process_nueBNB(files_list)
    written_list = Path(written_list)
    written_list.parent.mkdir(parents=True, exist_ok=True)

    with written_list.open("w", encoding="utf-8") as out:
        for idx, entry in enumerate(entries, start=1):
            input_file = entry["input_file"]
            file_type = entry["file_type"]
            output_file = entry["output_file"]

            if _output_already_processed(output_file):
                print(
                    f"\n[{idx}/{len(entries)}] {input_file} "
                    f"({file_type} -> {output_file}"
                    " [already processed, skipping]"
                )
            else:
                print(
                    f"\n[{idx}/{len(entries)}] {input_file} "
                    f"({file_type} -> {output_file}"
                )

                process_ntuple(
                    input_file,
                    output_file,
                    max_events=max_events,
                    config_dir=config_dir,
                )

            out.write(f"{output_file} {file_type} \n")
            out.flush()

    print(f"\nWrote output file list to: {written_list}")


# ---------------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------------

def process_ntuple(
    input_file,
    output_file,
    max_events=None,
    config_dir=None,
):
    """
    Full pipeline:
      1. Load models.
      2. Open input file, locate Pandora tree.
      3. Extract features, compute BDT scores.
      4. Write output file with Pandora tree (+ bdt_score) and WireCell trees.
    """
    input_file = Path(input_file)
    output_file = Path(output_file)
    output_file.parent.mkdir(parents=True, exist_ok=True)

    pi0_booster, nonpi0_booster, ZP_booster = load_models(config_dir)

    TRAINVARZP = [
        "shrmoliereavg",
        "shr_score",
        "trkfit",
        "subcluster",
        "CosmicIPAll3D",
        "CosmicDirAll3D",
        "secondshower_Y_nhit",
        "secondshower_Y_vtxdist",
        "secondshower_Y_dot",
        "anglediff_Y",
        "secondshower_V_nhit",
        "secondshower_V_vtxdist",
        "secondshower_V_dot",
        "anglediff_V",
        "secondshower_U_nhit",
        "secondshower_U_vtxdist",
        "secondshower_U_dot",
        "anglediff_U",
        "shr_tkfit_2cm_dedx_U",
        "shr_tkfit_2cm_dedx_V",
        "shr_tkfit_2cm_dedx_Y",
        "shr_tkfit_gap10_dedx_U",
        "shr_tkfit_gap10_dedx_V",
        "shr_tkfit_gap10_dedx_Y",
        "shrMCSMom",
        "DeltaRMS2h",
        "shrPCA1CMed_5cm",
        "CylFrac2h_1cm",
    ]

    TRAINVARNP =[
        "shr_score",
        "tksh_distance",
        "tksh_angle",
        "shr_tkfit_dedx_max",
        "trkfit",
        "trkpid", ## trkpid
        "subcluster",
        "shrmoliereavg",
        "trkshrhitdist2",
        "hits_ratio",
        "secondshower_Y_nhit",
        "secondshower_Y_vtxdist",
        "secondshower_Y_dot",
        "anglediff_Y",
        "CosmicIPAll3D",
        "CosmicDirAll3D",
    ]


    print(f"\nInput  : {input_file}")
    print(f"Output : {output_file}")
    print(repr(os.path.abspath(str(input_file))))
    # Open with PyROOT and locate the Pandora tree.
    src = ROOT.TFile.Open(str(input_file), "READ")
    print("input file opened in read mode")
    if not src or src.IsZombie():
        raise IOError(f"Cannot open input file: {input_file}")
    print("input file is not zombie")

    missing = []
    try:
        print("\n[1/3] Locating Pandora tree ...")
        pandora_path, pandora_tree, pandora_suffix = find_pandora_tree(src)
        print(f"Using Pandora tree: {pandora_path}")

        print(f"\n[2/3] Extracting features and computing BDT scores ...")
        features = extract_bdt_features(
            pandora_tree,
            feature_order=TRAINVARNP,
            max_events=max_events,
        )

        featuresZP = extract_bdt_features(
            pandora_tree,
            feature_order=TRAINVARZP,
            max_events=max_events,
        )
        n_events = features.shape[0]
        print(f"  Events : {n_events}, Features : {features.shape[1]}")
        print(f"  Events : {n_events}, FeaturesZP : {featuresZP.shape[1]}")

        print(f"  Cleaning sentinel / bad values (matching notebook logic) ...")
        features = _clean_features(features, TRAINVARNP)
        featuresZP = _clean_features(featuresZP, TRAINVARZP)

        dmatrix = xgb.DMatrix(features, feature_names=TRAINVARNP,
                               missing=np.nan)
        dmatrixZP = xgb.DMatrix(featuresZP, feature_names=TRAINVARZP,
                               missing=np.nan)

        scorespi0 = pi0_booster.predict(dmatrix, ntree_limit=pi0_booster.best_iteration)
        scoresnonpi0 = nonpi0_booster.predict(dmatrix, ntree_limit=nonpi0_booster.best_iteration)
        scoresZP = ZP_booster.predict(dmatrixZP, ntree_limit=ZP_booster.best_iteration)

        print(f"  PI0 Score range : [{scorespi0.min():.4f}, {scorespi0.max():.4f}]")

        print(f"\n[3/3] Writing output file ...")
        dst = ROOT.TFile.Open(str(output_file), "RECREATE")
        if not dst or dst.IsZombie():
            raise IOError(f"Cannot create output file: {output_file}")
        print("about to enter final try")
        try:
            # Copy everything, adding bdt_score only to the Pandora tree.
            _copy_object_recursive(
                src,
                dst,
                target_tree_path=pandora_path,
                pi0score=scorespi0,
                nonpi0score=scoresnonpi0,
                ZPscore=scoresZP,
                max_events=max_events,
                suffix=pandora_suffix,
            )
            print("about to WRITE")
            dst.Write("", ROOT.TObject.kOverwrite)

        finally:
            try:
                dst.Close()
            except Exception:
                pass

    finally:
        try:
            src.Close()
        except Exception:
            pass

    print(f"\nDone. Output written to: {output_file}")
    print(f"  Pandora tree : {pandora_path}  (+ bdt_score)")

    return str(output_file)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Add XGBoost BDT scores to ntuples using PyROOT",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("input", nargs="?", help="Input ROOT ntuple file")
    parser.add_argument("output", nargs="?", help="Output ROOT ntuple file")
    parser.add_argument(
        "--max-events",
        type=int,
        default=None,
        help="Maximum number of events to process (default: all)",
    )
    parser.add_argument(
        "--config-dir",
        default=str(REPO_DIR / "configs" / "bdt"),
        help="Directory containing BDT output model",
    )
    parser.add_argument(
        "--files-list",
        default=str(REPO_DIR / "configs" / "files_to_process_nueBNB.txt"),
        help="Batch input list file (used when no positional input/output are given)",
    )
    parser.add_argument(
        "--written-list",
        default=str(REPO_DIR / "configs" / "files_to_process_nueBNB_bdt.txt"),
        help="Batch output list file containing the created ROOT files",
    )

    args = parser.parse_args()

    try:
        if (args.input is None) != (args.output is None):
            parser.error("Either provide both input and output, or provide neither.")

        if args.input is not None:
            output_file = args.output
            if output_file is None:
                output_file = str(_default_bdt_output_file(args.input))
            process_ntuple(
                args.input,
                output_file,
                max_events=args.max_events,
                config_dir=args.config_dir,
            )
        else:
            process_batch(
                files_list=args.files_list,
                written_list=args.written_list,
                max_events=args.max_events,
                config_dir=args.config_dir,
            )

    except Exception as exc:
        print(f"\nError: {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
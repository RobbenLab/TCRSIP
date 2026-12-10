#!/usr/bin/env python3

# Build step for the ML side of the notebook's Interaction Prediction section. Writes the
# list of structures TCRSIP_predict.py trains the feature models on, so the notebook does
# not need ./dat (2600 structure folders, ~13 s to scan) to reproduce the training set.
#
# A structure is kept when it is
#   - labelled   : has a row in Annotation.csv with a non-null response
#   - featurised : has a row in features.csv
#   - well folded: its ./dat/<name>/<name>.json Scoring.Final is at or above the
#                  misfold threshold (the same filter as TCRclassifier.getMisfolded)
#
# Also copies best_params.json next to the helper, since data/ML/Params/ is gitignored and
# the notebook fetches the helper directory from GitHub.
#
#   python TCRSIP_versions/build_train_list.py
#
# Run from the repository root. Rerun after features.csv, Annotation.csv or ./dat change.

import json
import os
import shutil

import pandas as pd

ANNOTATION_CSV = "./data/ML/Annotation.csv"
FEATURES_CSV = "./data/Features/features.csv"
PARAMS_FILE = "./data/ML/Params/best_params.json"
DAT_DIR = "./dat"
HELPER_DIR = "./TCRSIP_versions/Helper"
OUTFILE = os.path.join(HELPER_DIR, "train_structures.txt")
PARAMS_OUT = os.path.join(HELPER_DIR, "best_params.json")

MISFOLD_THRESHOLD = 0.8  #matches InferML.py; drops ~60 poorly folded structures
ID_COL, LABEL_COL = "name", "response"


def misfoldedNames(datDir, threshold):
    """Names whose <datDir>/<name>/<name>.json Scoring.Final is below threshold. Structures
    with no json or no Final score are not judged misfolded - the features.csv membership
    check below is what actually decides whether they can be trained on."""
    bad = []
    if not os.path.isdir(datDir):
        print(f"Note: {datDir} not found, no misfold filter applied")
        return bad
    for name in sorted(os.listdir(datDir)):
        path = os.path.join(datDir, name, f"{name}.json")
        if not os.path.isfile(path):
            continue
        with open(path) as f:
            final = json.load(f).get("Scoring", {}).get("Final")
        if final is not None and float(final) < threshold:
            bad.append(name)
    return bad


def main():
    annotation = pd.read_csv(ANNOTATION_CSV)
    features = pd.read_csv(FEATURES_CSV, usecols=[ID_COL])
    os.makedirs(HELPER_DIR, exist_ok=True)

    labelled = annotation.dropna(subset=[LABEL_COL])
    featurised = set(features[ID_COL])
    misfolded = set(misfoldedNames(DAT_DIR, MISFOLD_THRESHOLD))

    keep = sorted(n for n in labelled[ID_COL]
                  if n in featurised and n not in misfolded)
    with open(OUTFILE, "w", newline="\n") as f:
        f.write("".join(f"{n}\n" for n in keep))

    #Report what each filter removed, so a shrinking training set is noticed here
    dropped_unfeaturised = sorted(set(labelled[ID_COL]) - featurised)
    dropped_misfolded = sorted(set(labelled[ID_COL]) & featurised & misfolded)
    labels = labelled.set_index(ID_COL)[LABEL_COL]
    kept_labels = labels.reindex(keep).astype(int)
    print(f"{len(annotation)} annotation rows, {len(labelled)} labelled, "
          f"{len(featurised)} featurised")
    print(f"  dropped {len(dropped_unfeaturised)} with no features.csv row")
    print(f"  dropped {len(dropped_misfolded)} misfolded (Scoring.Final < {MISFOLD_THRESHOLD})")
    print(f"-> {len(keep)} training structures "
          f"({int(kept_labels.sum())} interacting, {int((kept_labels == 0).sum())} not) -> {OUTFILE}")

    if os.path.isfile(PARAMS_FILE):
        shutil.copyfile(PARAMS_FILE, PARAMS_OUT)
        print(f"Copied {PARAMS_FILE} -> {PARAMS_OUT}")
    else:
        print(f"Note: {PARAMS_FILE} not found, {PARAMS_OUT} left as it is")


if __name__ == "__main__":
    main()

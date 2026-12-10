"""
Build Helper/feature_reference.json: the positive/negative feature distributions
the dashboard's Features tab plots the query structure against.

Run from the repository root, whenever data/Features/features.csv or
data/ML/Annotation.csv changes:

    python TCRSIP_versions/build_feature_reference.py

features.csv is 17.7 MB and the dashboard only needs the shape of each
distribution, so this reduces it to one violin curve plus quantiles per
(feature, MHC class, response). Nothing per-structure is kept.

Every feature is normalized first, by the rules in NORMALIZERS below, so the
reference and the query structure are always compared on the same scale.
"""
import json
import os
import sys
from datetime import date

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

FEATURES_CSV   = os.path.join("data", "Features", "features.csv")
ANNOTATION_CSV = os.path.join("data", "ML", "Annotation.csv")
OUTFILE        = os.path.join("TCRSIP_versions", "Helper", "feature_reference.json")

GRID = 32          #points per violin curve
DENSITY_SCALE = 1000   #curves stored as ints 0..DENSITY_SCALE to keep the file small

#The 15 per-region residue-composition families of the Sequence group.
SEQUENCE_FAMILIES = [
    "Total", "Total_MHCa", "Total_MHCb", "Total_Peptide", "Total_TCRa", "Total_TCRb",
    "MHCha", "MHChb", "Peptide",
    "CDR1a", "CDR2a", "CDR3a", "CDR1b", "CDR2b", "CDR3b",
]
#Families of the Structure and Physics groups, in the order makeRow writes them.
STRUCTURE_FAMILIES = [
    "r", "tilt", "twist", "SASA", "distance", "polar_distance", "nonpolar_distance",
    "p_np_distance", "charged_distance", "aromatic_distance", "aro_charge_distance",
    "region_angle", "volume", "proximity",
]
PHYSICS_FAMILIES = [
    "clashes", "hbonds", "hydrophobic", "ionic", "pi-pi", "aro-sul", "cat-pi", "energy",
]
#Interaction counts, normalized per residue of the whole complex.
COUNT_FAMILIES = ["clashes", "hbonds", "hydrophobic", "ionic", "pi-pi", "aro-sul", "cat-pi"]

TOTAL_RESIDUES = "Total:Num_Residues"
TOTAL_SA       = "SASA:Total:sa"
TOTAL_ENERGY   = "energy:total_energy:Gcom"


def normalizerFor(column):
    """
    The column each feature is divided by, or None if it is used as it is.
    This is the single place the normalization rules live; edit here to change
    how a family is scaled.
    """
    family = column.split(":")[0]

    #Sequence: residue counts and sums as a fraction of their own region, and
    #each region's residue count as a fraction of the whole complex.
    if family in SEQUENCE_FAMILIES:
        if column.endswith(":Num_Residues"):
            return None if column == TOTAL_RESIDUES else TOTAL_RESIDUES
        return f"{family}:Num_Residues"

    #Geometry of the complex as a whole: left raw.
    if family in ("r", "tilt", "twist"):
        return None

    #Surface areas as a fraction of the complex's total surface area.
    #percent_buried is already a fraction.
    if family == "SASA":
        if column == TOTAL_SA or column.endswith(":percent_buried"):
            return None          #the normalizer itself, and an existing fraction
        return TOTAL_SA

    #Interaction counts per residue.
    if family in COUNT_FAMILIES:
        return TOTAL_RESIDUES

    #Per-region Rosetta energies as a fraction of the complex's total energy;
    #the four total_energy terms are left raw.
    if family == "energy":
        return None if column.startswith("energy:total_energy") else TOTAL_ENERGY

    #distance/angle/volume/proximity families: raw. Distances are already in
    #Angstrom, angles in radians and proximity/fill are already fractions.
    return None


def buildGroups(columns):
    """Split the feature columns into the three groups the dashboard shows."""
    groups = {"Sequence": [], "Structure": [], "Physics": []}
    skipped = []
    for column in columns:
        if column in ("name", "MHC_class"):
            continue      #MHC_class picks the cohort; it is not plotted as a feature
        family = column.split(":")[0]
        if family in SEQUENCE_FAMILIES:
            groups["Sequence"].append(column)
        elif family in STRUCTURE_FAMILIES:
            groups["Structure"].append(column)
        elif family in PHYSICS_FAMILIES:
            groups["Physics"].append(column)
        else:
            skipped.append(column)
    return groups, skipped


def normalizeFrame(frame, columns, normalizers):
    """Every feature column divided by its normalizer, as a new frame."""
    series = {}
    for column in columns:
        values = pd.to_numeric(frame[column], errors="coerce")
        divisor = normalizers.get(column)
        if divisor is not None and divisor in frame.columns:
            scale = pd.to_numeric(frame[divisor], errors="coerce")
            scale = scale.where(scale.abs() > 1e-12)   #0 divisor -> NaN, not inf
            values = values / scale
        series[column] = values.replace([np.inf, -np.inf], np.nan)
    #Built in one go: adding 700 columns one at a time fragments the frame.
    return pd.concat(series, axis=1)


def violin(values, grid):
    """
    A kernel density curve for values on grid, scaled so its peak is 1, plus the
    five-number summary. Returns None when there is nothing to draw.
    """
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if values.size < 3:
        return None
    quantiles = [float(np.min(values)), float(np.percentile(values, 25)),
                 float(np.median(values)), float(np.percentile(values, 75)),
                 float(np.max(values))]
    spread = values.std()
    if not np.isfinite(spread) or spread < 1e-12:
        #Every structure has the same value: draw a single spike at it.
        density = np.zeros(len(grid))
        density[int(np.argmin(np.abs(grid - values[0])))] = 1.0
    else:
        try:
            density = gaussian_kde(values)(grid)
        except Exception:
            return None
        peak = density.max()
        if not np.isfinite(peak) or peak <= 0:
            return None
        density = density / peak
    return {
        "d": [int(round(d * DENSITY_SCALE)) for d in np.clip(density, 0, 1)],
        "n": int(values.size),
        "q": [round(q, 6) for q in quantiles],
    }


def main():
    for path in (FEATURES_CSV, ANNOTATION_CSV):
        if not os.path.isfile(path):
            sys.exit(f"missing {path} - run this from the repository root")

    features = pd.read_csv(FEATURES_CSV)
    annotation = pd.read_csv(ANNOTATION_CSV, index_col=0)
    merged = features.merge(annotation[["name", "response"]], on="name", how="inner")
    print(f"{len(features)} structures, {len(merged)} with an annotation")

    groups, skipped = buildGroups(features.columns)
    columns = groups["Sequence"] + groups["Structure"] + groups["Physics"]
    if skipped:
        print(f"not in any group, skipped: {skipped}")
    print({name: len(cols) for name, cols in groups.items()})

    normalizers = {column: normalizerFor(column) for column in columns}
    normalized = normalizeFrame(merged, columns, normalizers)
    normalized = normalized.assign(
        MHC_class=pd.to_numeric(merged["MHC_class"], errors="coerce"),
        response=pd.to_numeric(merged["response"], errors="coerce"),
    )

    counts = {}
    cohorts = {}
    for mhcClass in (1, 2):
        counts[str(mhcClass)] = {}
        for response in (0, 1):
            mask = (normalized["MHC_class"] == mhcClass) & (normalized["response"] == response)
            cohorts[(mhcClass, response)] = normalized.loc[mask]
            counts[str(mhcClass)][str(response)] = int(mask.sum())
    print("cohort sizes:", counts)

    out = {}
    empty = 0
    for column in columns:
        #One grid per feature, spanning every cohort, so the curves line up.
        allValues = normalized[column].to_numpy(dtype=float)
        allValues = allValues[np.isfinite(allValues)]
        if allValues.size < 3:
            empty += 1
            continue
        lo, hi = float(allValues.min()), float(allValues.max())
        if hi - lo < 1e-12:
            hi = lo + 1e-6
        pad = (hi - lo) * 0.05
        grid = np.linspace(lo - pad, hi + pad, GRID)

        entry = {"lo": round(float(grid[0]), 6), "hi": round(float(grid[-1]), 6)}
        for mhcClass in (1, 2):
            byResponse = {}
            for response in (0, 1):
                curve = violin(cohorts[(mhcClass, response)][column], grid)
                if curve is not None:
                    byResponse[str(response)] = curve
            if byResponse:
                entry[str(mhcClass)] = byResponse
        if len(entry) > 2:
            out[column] = entry
        else:
            empty += 1

    payload = {
        "meta": {
            "built": date.today().isoformat(),
            "grid": GRID,
            "density_scale": DENSITY_SCALE,
            "source": {"features": FEATURES_CSV, "annotation": ANNOTATION_CSV},
            "counts": counts,
        },
        "groups": groups,
        "normalizers": normalizers,
        "features": out,
    }
    os.makedirs(os.path.dirname(OUTFILE), exist_ok=True)
    with open(OUTFILE, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, separators=(",", ":"))
    size = os.path.getsize(OUTFILE) / 1024 / 1024
    print(f"{len(out)} features with curves ({empty} skipped) -> {OUTFILE} ({size:.2f} MB)")


if __name__ == "__main__":
    main()

#TCRSIP_predict.py - the Interaction Prediction step: runs both prediction pipelines on
#the structures the feature step just processed and records every model's result, plus an
#ensemble, under the JSON's "Inference" key.
#
#This condenses src/InferML.py (feature models) and src/Resnet/InferDL.py (map model) into
#one helper so the notebook calls a single entry point, runPrediction(). Like the other
#helpers this file has no imports of its own: it is exec'd into the notebook's namespace
#and uses what the notebook imported -
#  os, json, shutil, tempfile, time, numpy as np, pandas as pd, tqdm,
#  torch, sklearn (sklearn.base/calibration/impute/pipeline/preprocessing/
#  linear_model/ensemble/svm/neighbors/neural_network), and the three ResNet modules
#  build_inputs, tcr_dataset, tcr_model (shipped alongside this file).
#
#The two pipelines need different things, which is why they are staged differently:
#
#  Feature models - six sklearn classifiers, not shipped pre-fitted. They are trained here
#    on the full labelled set (data/Features/features.csv + data/ML/Annotation.csv, subset
#    to train_structures.txt) with the tuned hyperparameters in best_params.json, then
#    applied to the new structures' feature rows. ~40 s for all six; the fitted pipelines
#    are cached in FEATURE_MODELS so re-running the cell does not retrain.
#
#  Map model - a trained ResNet checkpoint (model_checkpoints/full_v1.pt). Its inputs are
#    2D residue-pair maps that have to be built from the structures first, and
#    build_inputs.py wants the ./dat layout (<name>/<name>.json + <name>/Structure/
#    Complex.pdb) rather than the notebook's Results layout. So each structure is staged
#    into a temporary directory, the maps are built there, the checkpoint is run, and the
#    whole directory is deleted - the .npz maps are ~17 MB each and are of no use after.
#
#Every result is written to Results/<name>/Structure/<name>.json under "Inference", one
#entry per model plus three ensembles - "ML Ensemble" and "DL Ensemble" (each pipeline's own
#mean) and "Ensemble" (the mean of those two, so the pipelines weigh equally however many
#models each has) - all with the same four fields:
#  Prob   probability of interaction, 0-1
#  Pred   predicted class at THRESHOLD (1 = interacting)
#  Model  which estimator or checkpoint produced it
#  Kind   "Feature", "Map" or "Ensemble"
#
#The same results also go to one csv beside the feature table - prediction_summary.csv, a
#row per structure giving what it is (MHC class, peptide, CDR loops, fold score) and what
#every model made of it, so the run can be read without opening each structure's JSON.

#################################################
##############Settings###########################
#################################################

#Where the training data and the checkpoint are looked for by default. The notebook
#downloads these next to itself (see the "Install dependencies" cell).
FEATURES_CSV    = "./data/Features/features.csv"   #labelled structures' feature matrix
ANNOTATION_CSV  = "./data/ML/Annotation.csv"       #labelled structures' response
CHECKPOINT_DIR  = "./model_checkpoints"            #full_v1.pt + model_info.json + channel_stats.npz
CHECKPOINT_FILE = "full_v1.pt"
#These two are build products of TCRSIP_versions/build_train_list.py and ship in Helper/
TRAIN_LIST      = "train_structures.txt"           #structures the feature models train on
PARAMS_FILE     = "best_params.json"               #tuned hyperparameters per classifier

ID_COL, LABEL_COL = "name", "response"
THRESHOLD = 0.5          #probability cutoff for Pred, for every model and the ensemble
MAP_MODEL_KEY = "ResNet" #Inference key the map model's result is written under
#The ensembles, in two levels: one per pipeline, then the overall mean of those. Each entry
#is (Inference key, the Kind of model it averages); ENSEMBLE_KEY averages the two.
ENSEMBLE_GROUPS = [("ML Ensemble", "Feature"), ("DL Ensemble", "Map")]
ENSEMBLE_KEY = "Ensemble"
BATCH_SIZE = 8           #map model batches; each canvas is 51 x 512 x 512 floats
#Every parameter of the map model comes out of model_checkpoints/model_info.json, written by
#the training run beside the checkpoint, so nothing about the architecture is duplicated
#here. MODEL_INFO_FILE is read by loadMapModel; these are the keys it uses:
#  channels, canvas_size, layers  must match the checkpoint, so they are required
#  dropout, conv_dropout, hidden, base_filters, pool_size, max_filters  architecture,
#                                 passed through when present (build_resnet's own defaults
#                                 apply otherwise - they are not restated here)
#  features, anchor, pad_value    how the maps are loaded onto the canvas
#  normalized                     whether to apply channel_stats.npz
#  run                            the model name recorded in the JSON's Inference block
MODEL_INFO_FILE = "model_info.json"
CHANNEL_STATS_FILE = "channel_stats.npz"
MODEL_INFO_REQUIRED = ["channels", "canvas_size", "layers", "features", "anchor", "pad_value"]
MODEL_INFO_ARCH = ["dropout", "conv_dropout", "hidden", "base_filters", "pool_size", "max_filters"]
#How the SVM's probability is calibrated - it has none of its own (see probabilityEstimator).
#  "cv"    CalibratedClassifierCV, what sklearn recommends and what works past sklearn 1.11
#  "platt" SVC(probability=True), what src/InferML.py used; deprecated from sklearn 1.9
#The two disagree by enough to flip the SVM's call on borderline structures, so this is a
#single switch rather than a version check.
SVM_CALIBRATION = "cv"

#The run summary csv, written beside the feature table: one row per structure, what the
#structure is followed by what every model made of it. runPrediction writes it to
#<resultsDir>/SUMMARY_FILE unless it is given another path.
SUMMARY_FILE = "prediction_summary.csv"
#Which annotated regions get a sequence column, in the order the columns appear. Each is
#(column, chain, Region key) and is sliced out of that chain's Sequence entry. The peptide
#is not here: its chain is the region, so its whole sequence is taken directly.
SUMMARY_REGIONS = [
  ("CDR1a", "TCRa", "CDR1a"), ("CDR2a", "TCRa", "CDR2a"), ("CDR3a", "TCRa", "CDR3a"),
  ("CDR1b", "TCRb", "CDR1b"), ("CDR2b", "TCRb", "CDR2b"), ("CDR3b", "TCRb", "CDR3b"),
]
#The columns of the summary that describe the structure rather than score it, in order.
SUMMARY_INFO = ([ID_COL, "Structure", "MHC_class", "Peptide", "Peptide_length"]
                + [c for c, _, _ in SUMMARY_REGIONS] + ["Fold_score"])

#Cache for the fitted feature pipelines: (pipelines, featureColumns, trainedOn).
#Training is the slow part of this step, so it is done once per session.
FEATURE_MODELS = None


def defaultModels():
  #The six classifiers of TCRclassifier.DEFAULT_MODELS, rebuilt here so the helper does not
  #need src/TCRclassifier.py (which pulls in matplotlib, tqdm and scipy at import time).
  #Keep in step with DEFAULT_MODELS if that list changes.
  return {
    "Logistic Regression":    sklearn.linear_model.LogisticRegression(max_iter=1000, random_state=42),
    "Random Forest":          sklearn.ensemble.RandomForestClassifier(random_state=42),
    "Gradient Boosting":      sklearn.ensemble.GradientBoostingClassifier(random_state=42),
    #Plain SVC, as DEFAULT_MODELS has it; probabilityEstimator wraps it below so that
    #predict_proba works (the model comparison only needed decision_function's raw score).
    "Support Vector Machine": sklearn.svm.SVC(random_state=42),
    "K-Nearest Neighbors":    sklearn.neighbors.KNeighborsClassifier(),
    "Multilayer Perceptron":  sklearn.neural_network.MLPClassifier(max_iter=500, random_state=42),
  }


#################################################
##########Feature model training##################
#################################################


def probabilityEstimator(estimator):
  #SVC has no predict_proba unless it is calibrated; SVM_CALIBRATION picks how. Called after
  #the tuned parameters are set, since those name the SVC's own parameters (C, gamma, kernel)
  #and not a wrapper's. Non-SVC estimators are returned untouched.
  if not isinstance(estimator, sklearn.svm.SVC):
    return estimator
  if SVM_CALIBRATION == "platt":
    return sklearn.base.clone(estimator).set_params(probability=True)
  return sklearn.calibration.CalibratedClassifierCV(estimator, method="sigmoid", cv=5,
                                                    ensemble=False)


def readTrainList(helperDir):
  #The structures the feature models train on: labelled, present in features.csv, and not
  #misfolded. Precomputed by build_train_list.py so this step does not need ./dat.
  path = os.path.join(helperDir, TRAIN_LIST)
  if not os.path.isfile(path):
    raise FileNotFoundError(f"{path} not found; build it with TCRSIP_versions/build_train_list.py")
  with open(path) as f:
    return [line.strip() for line in f if line.strip()]


def readParams(helperDir):
  #Tuned hyperparameters per classifier, from the FullRun/All random search. A classifier
  #with no entry keeps its defaults rather than being dropped.
  path = os.path.join(helperDir, PARAMS_FILE)
  if not os.path.isfile(path):
    print(f"Note: {path} not found, training with default hyperparameters")
    return {}
  with open(path) as f:
    return json.load(f)


def loadTrainingSet(featuresCsv, annotationCsv, trainNames):
  #Build (X, y, featureColumns) for the trainNames rows that both tables have.
  featureFrame = pd.read_csv(featuresCsv)
  responseFrame = pd.read_csv(annotationCsv)
  featureColumns = [c for c in featureFrame.columns if c != ID_COL]

  wanted = set(trainNames)
  featureFrame = featureFrame[featureFrame[ID_COL].isin(wanted)]
  merged = responseFrame.merge(featureFrame, on=ID_COL, how="inner").dropna(subset=[LABEL_COL])
  missing = sorted(wanted - set(merged[ID_COL]))
  if missing:
    print(f"Note: {len(missing)} of {len(trainNames)} training structures are not in both "
          f"tables and were skipped: {missing[:10]}{'...' if len(missing) > 10 else ''}")

  X = merged[featureColumns].apply(pd.to_numeric, errors="coerce").reset_index(drop=True)
  y = merged[LABEL_COL].astype(int).reset_index(drop=True)
  return X, y, featureColumns


def buildPipeline(estimator):
  #Median imputation then standardisation, as the model comparison used. keep_empty_features
  #keeps all-NaN columns (a class-II-only feature in an all-class-I batch) in place so the
  #column count stays fixed.
  return sklearn.pipeline.Pipeline([
    ("imputer", sklearn.impute.SimpleImputer(strategy="median", keep_empty_features=True)),
    ("scaler",  sklearn.preprocessing.StandardScaler()),
    ("model",   sklearn.base.clone(estimator)),
  ])


def trainFeatureModels(featuresCsv=None, annotationCsv=None, helperDir=None, modelNames=None,
                       refit=False):
  """Fit every feature classifier on the full labelled set and return
  (pipelines, featureColumns). Cached in FEATURE_MODELS; pass refit=True to retrain."""
  global FEATURE_MODELS
  featuresCsv   = featuresCsv   or FEATURES_CSV
  annotationCsv = annotationCsv or ANNOTATION_CSV
  helperDir     = helperDir     or globals().get("helper_dir", ".")

  models = defaultModels()
  names = list(models) if modelNames is None else [n for n in modelNames if n in models]
  if FEATURE_MODELS is not None and not refit and set(FEATURE_MODELS[0]) == set(names):
    return FEATURE_MODELS[0], FEATURE_MODELS[1]

  trainNames = readTrainList(helperDir)
  X, y, featureColumns = loadTrainingSet(featuresCsv, annotationCsv, trainNames)
  params = readParams(helperDir)
  print(f"Training {len(names)} feature model(s) on {len(X)} structures "
        f"({int(y.sum())} interacting), {len(featureColumns)} features")

  pipelines = {}
  for name in names:
    estimator = models[name]
    if name in params:
      estimator = sklearn.base.clone(estimator).set_params(**params[name])
    estimator = probabilityEstimator(estimator)
    started = time.time()
    pipeline = buildPipeline(estimator)
    pipeline.fit(X, y)
    pipelines[name] = pipeline
    print(f"  trained {name} ({time.time() - started:.1f}s)")

  FEATURE_MODELS = (pipelines, featureColumns, len(X))
  return pipelines, featureColumns


#################################################
##########Feature model inference################
#################################################


def normalizeFeatures(featureFrame, featureColumns):
  """Line the extracted features up with the columns of the training features.csv.

  The feature step writes whatever it could compute for this batch, which is neither in the
  same order as the training matrix nor necessarily the same set: a column can be absent for
  every row here (SASA:MHCb:* when the batch is all MHC class I) and a future feature can be
  present that the models were never fitted on. Reindexing to featureColumns puts them in
  training order, adds the absent ones back as NaN - each fitted pipeline's imputer fills
  those with the training-set median, exactly as it did for class-I rows while training -
  and drops the ones the models cannot use."""
  extra = [c for c in featureFrame.columns if c not in featureColumns and c != ID_COL]
  missing = [c for c in featureColumns if c not in featureFrame.columns]
  if missing:
    print(f"Note: {len(missing)} training feature(s) absent from the new features "
          f"(median-imputed): {missing[:5]}{'...' if len(missing) > 5 else ''}")
  if extra:
    print(f"Note: {len(extra)} new feature(s) are not in the training matrix and were "
          f"ignored: {extra[:5]}{'...' if len(extra) > 5 else ''}")
  return featureFrame.reindex(columns=featureColumns).apply(pd.to_numeric, errors="coerce")


def predictFeatureModels(featureFrame, pipelines, featureColumns, threshold=THRESHOLD):
  """Run every fitted pipeline over the new feature rows.
  Returns {structureName: {modelName: {"Prob", "Pred", "Model", "Kind"}}}."""
  X = normalizeFeatures(featureFrame, featureColumns)
  names = list(featureFrame[ID_COL])
  results = {n: {} for n in names}
  for modelName, pipeline in pipelines.items():
    probabilities = pipeline.predict_proba(X)[:, 1]
    for name, probability in zip(names, probabilities):
      results[name][modelName] = {
        "Prob":  float(probability),
        "Pred":  int(probability >= threshold),
        "Model": modelName,
        "Kind":  "Feature",
      }
  return results


#################################################
##########Map model input staging################
#################################################


def stageStructures(resultsDir, names, workDir):
  """Copy each structure into the ./dat layout build_inputs.py reads, under workDir:

    <workDir>/<name>/<name>.json          from Results/<name>/Structure/<name>.json
    <workDir>/<name>/Structure/Complex.pdb  from Results/<name>/Structure/<name>.pdb

  Returns the names that could be staged. Copies rather than links so it works on Colab's
  mounted Drive, where symlinks are not reliable."""
  staged = []
  for name in names:
    source = os.path.join(resultsDir, name, "Structure")
    pdb, js = os.path.join(source, f"{name}.pdb"), os.path.join(source, f"{name}.json")
    if not (os.path.isfile(pdb) and os.path.isfile(js)):
      print(f"Note: {name} has no Structure/{name}.pdb + .json, not staged for the map model")
      continue
    target = os.path.join(workDir, name)
    os.makedirs(os.path.join(target, "Structure"), exist_ok=True)
    shutil.copyfile(js,  os.path.join(target, f"{name}.json"))
    shutil.copyfile(pdb, os.path.join(target, "Structure", "Complex.pdb"))
    staged.append(name)
  return staged


def buildMaps(datDir, inputDir, names):
  """Build one .npz residue-pair map per structure plus Input_structures.csv, by calling
  build_inputs.py's own build_one/write_index rather than its CLI so the work stays in this
  process. Returns the names that built; anything that raised is reported and skipped,
  since one unusable structure should not lose the batch."""
  os.makedirs(inputDir, exist_ok=True)
  built = []
  for name in tqdm(names, desc="Building input maps"):
    try:
      build_inputs.build_one(os.path.join(datDir, name), build_inputs.CHANNELS,
                             build_inputs.TRIM, inputDir, "Complex.pdb")
      built.append(name)
    except build_inputs.SkipComplex as e:
      print(f"Note: {name} skipped by build_inputs ({e})")
    except Exception as e:
      print(f"Error building the input map for {name}: {type(e).__name__}: {e}")
  if built:
    build_inputs.write_index(inputDir)
  return built


#################################################
##########Map model inference####################
#################################################


def loadMapModel(checkpointDir=None, checkpointFile=None, device=None):
  """Load the trained ResNet, with every parameter read from the two files the training run
  wrote beside it: model_info.json (architecture, channel set and canvas) and
  channel_stats.npz (the per-channel mean/std the maps are normalised with). Returns
  (model, info, stats, device); info is passed on to predictMapModel, which takes the
  canvas and channel settings from it too."""
  checkpointDir  = checkpointDir  or CHECKPOINT_DIR
  checkpointFile = checkpointFile or CHECKPOINT_FILE
  path = os.path.join(checkpointDir, checkpointFile)
  if not os.path.isfile(path):
    raise FileNotFoundError(
      f"{path} not found. It should be a ResNet state_dict with model_info.json and "
      f"channel_stats.npz alongside it in {checkpointDir}.")

  infoPath = os.path.join(checkpointDir, MODEL_INFO_FILE)
  if not os.path.isfile(infoPath):
    raise FileNotFoundError(f"{infoPath} not found; it holds the checkpoint's parameters "
                            f"and the training run writes it beside {checkpointFile}")
  with open(infoPath) as f:
    info = json.load(f)
  missing = [k for k in MODEL_INFO_REQUIRED if k not in info]
  if missing:
    raise ValueError(f"{infoPath} is missing {missing}; it does not describe this checkpoint")

  device = torch.device(device or ("cuda:0" if torch.cuda.is_available() else "cpu"))
  stats = None
  if info.get("normalized"):
    statsPath = os.path.join(checkpointDir, CHANNEL_STATS_FILE)
    if not os.path.isfile(statsPath):
      raise FileNotFoundError(f"{infoPath} says the maps are normalised but {statsPath} "
                              f"is not there to normalise them with")
    with np.load(statsPath) as d:
      stats = (d["mean"], d["std"])

  #Only the keys model_info.json actually has are passed on, so build_resnet's own defaults
  #cover anything an older checkpoint's file left out instead of a second copy of them here.
  architecture = {k: info[k] for k in MODEL_INFO_ARCH if info.get(k) is not None}
  model = tcr_model.build_resnet(len(info["channels"]), img_size=info["canvas_size"],
                                 layers=info["layers"], **architecture)
  model.load_state_dict(torch.load(path, map_location=device, weights_only=True))
  return model.to(device).eval(), info, stats, device


def predictMapModel(inputDir, names, checkpointDir=None, checkpointFile=None,
                    threshold=THRESHOLD, device=None, batchSize=BATCH_SIZE):
  """Run the checkpoint over the maps in inputDir.
  Returns {structureName: {MAP_MODEL_KEY: {"Prob", "Pred", "Model", "Kind"}}}."""
  model, info, stats, device = loadMapModel(checkpointDir, checkpointFile, device)
  samples = tcr_dataset.load_inputs(os.path.join(inputDir, "Input_structures.csv"))
  samples = samples[samples["Name"].isin(set(names))]
  if samples.empty:
    return {}

  dataset = tcr_dataset.TCRMapDataset(
    samples, features=info["features"], name_col="Name", label_col=None, stats=stats,
    canvas_size=info["canvas_size"], anchor=info["anchor"], pad_value=info["pad_value"])
  if dataset.channel_names != info["channels"]:
    raise ValueError("The input maps were built with a different channel set than the "
                     "checkpoint was trained on; build_inputs.py and the checkpoint disagree")
  loader = tcr_dataset.make_loader(dataset, batch_size=batchSize, shuffle=False)

  modelName = info.get("run") or (checkpointFile or CHECKPOINT_FILE)
  results = {}
  with torch.no_grad():
    for images, _, batchNames in loader:
      probabilities = torch.softmax(model(images.to(device)), dim=1)[:, 1].cpu().numpy()
      for name, probability in zip(batchNames, probabilities):
        results[name] = {MAP_MODEL_KEY: {
          "Prob":  float(probability),
          "Pred":  int(probability >= threshold),
          "Model": modelName,
          "Kind":  "Map",
        }}
  return results


def runMapPrediction(resultsDir, names, workRoot=None, checkpointDir=None, checkpointFile=None,
                     threshold=THRESHOLD, device=None, batchSize=BATCH_SIZE, keepWork=False):
  """Stage the structures, build their maps, predict, then delete the whole working
  directory. Returns {structureName: {MAP_MODEL_KEY: {...}}}, empty if nothing could run -
  a missing checkpoint or PyRosetta only costs this half of the prediction."""
  workRoot = workRoot or resultsDir
  os.makedirs(workRoot, exist_ok=True)
  workDir = tempfile.mkdtemp(prefix="map_input_", dir=workRoot)
  try:
    staged = stageStructures(resultsDir, names, workDir)
    if not staged:
      return {}
    inputDir = os.path.join(workDir, "Input")
    built = buildMaps(workDir, inputDir, staged)
    if not built:
      return {}
    return predictMapModel(inputDir, built, checkpointDir, checkpointFile,
                           threshold, device, batchSize)
  finally:
    if keepWork:
      print(f"Kept the map model's working directory: {workDir}")
    else:
      shutil.rmtree(workDir, ignore_errors=True)


#################################################
##########Ensemble and JSON output###############
#################################################


def meanResult(probabilities, members, description, threshold=THRESHOLD):
  #One ensemble entry, in the same four fields every Inference entry has.
  mean = float(np.mean(probabilities))
  return {
    "Prob":    mean,
    "Pred":    int(mean >= threshold),
    "Model":   description,
    "Kind":    "Ensemble",
    "Members": list(members),
  }


def ensembleResults(modelResults, threshold=THRESHOLD):
  """The three ensembles for one structure, as {key: entry}: each pipeline's own mean, then
  the mean of those two.

  Averaging in two levels rather than over all models at once is what keeps the two
  pipelines weighted equally. There are six feature models and one map model, so a flat mean
  would give the map model a seventh of the say and any new feature classifier would dilute
  it further; this way each pipeline is worth half whatever it is made of. A pipeline that
  produced nothing is left out of both levels, so the overall ensemble is the surviving
  pipeline's own mean rather than being dragged toward it."""
  out = {}
  for key, kind in ENSEMBLE_GROUPS:
    members = sorted(n for n, r in modelResults.items() if r.get("Kind") == kind)
    if members:
      probabilities = [modelResults[n]["Prob"] for n in members]
      out[key] = meanResult(probabilities, members, f"mean of {len(members)}", threshold)
  if out:
    members = [k for k, _ in ENSEMBLE_GROUPS if k in out]
    probabilities = [out[k]["Prob"] for k in members]
    out[ENSEMBLE_KEY] = meanResult(
      probabilities, members,
      "mean of " + " and ".join(k.split()[0] for k in members), threshold)
  return out


def writeInference(resultsDir, name, modelResults, ensembles=None):
  #Record this structure's results in Results/<name>/Structure/<name>.json under
  #"Inference", alongside Scoring and Features, so the folder stays the one place to look up
  #everything known about a structure. Replaces any previous Inference block, so re-running
  #the step does not leave results from models that no longer ran.
  path = os.path.join(resultsDir, name, "Structure", f"{name}.json")
  if not os.path.isfile(path):
    print(f"Note: no {path}, Inference not recorded for {name}")
    return False
  with open(path) as f:
    js = json.load(f)
  js["Inference"] = dict(modelResults)
  js["Inference"].update(ensembles or {})
  with open(path, "w") as f:
    json.dump(js, f, indent=4)
  return True


def inferenceColumns(allResults):
  """The model keys to make columns from, ensembles first - the overall one, then each
  pipeline's - so the numbers actually being read come before the models they are made of.
  Anything else follows in the order the pipelines produced it."""
  present = set()
  for models in allResults.values():
    present.update(models)
  columns = [k for k in [ENSEMBLE_KEY] + [g for g, _ in ENSEMBLE_GROUPS] if k in present]
  for models in allResults.values():
    for key in models:
      if key not in columns:
        columns.append(key)
  return columns


def inferenceTable(allResults):
  """One row per structure, a probability and a call per model, the ensembles first. Column
  names have their spaces underscored so the csv reads back without quoting surprises, and a
  model that did not run for a structure leaves empty cells rather than dropping the row."""
  if not allResults:
    return pd.DataFrame()
  columns = inferenceColumns(allResults)
  rows = []
  for name, models in allResults.items():
    row = {ID_COL: name}
    for key in columns:
      result = models.get(key) or {}
      prefix = key.replace(" ", "_")
      row[f"{prefix}_Prob"] = result.get("Prob")
      row[f"{prefix}_Pred"] = result.get("Pred")
    rows.append(row)
  return pd.DataFrame(rows).sort_values(ID_COL).reset_index(drop=True)


def chainSequence(structJson, chain):
  """One chain's one-letter sequence, or "" when the structure has no such chain. Sequence
  entries are dicts ({"Seq": ..., "PDBseq": ...}), but a chain that was not found can be a
  bare string or the string "nan", which both read as missing here."""
  value = (structJson.get("Sequence") or {}).get(chain)
  if isinstance(value, dict):
    value = value.get("Seq", "")
  text = str(value or "").strip()
  return "" if text.lower() in ("nan", "none") else text


def regionSequence(structJson, chain, region):
  """The residues of one annotated region, sliced out of its chain's sequence. Region holds
  inclusive 0-based indices into that sequence; (0, 0) is what the structure step writes when
  the IMGT annotation failed, so it is treated as missing rather than as the first residue."""
  bounds = ((structJson.get("Region") or {}).get(chain) or {}).get(region)
  sequence = chainSequence(structJson, chain)
  if not sequence or not isinstance(bounds, (list, tuple)) or len(bounds) != 2:
    return ""
  try:
    start, stop = int(bounds[0]), int(bounds[1])
  except (TypeError, ValueError):
    return ""
  if (start, stop) == (0, 0) or stop < start or start < 0 or stop >= len(sequence):
    return ""
  return sequence[start:stop + 1]


def structureInfo(resultsDir, name):
  """What one structure is, read from its JSON: the modelled name, MHC class, the peptide it
  presents, the six CDR loops and how well the structure itself scored. Every field is
  present whether or not it could be read, so all rows of the summary share their columns."""
  info = {column: "" for column in SUMMARY_INFO}
  info[ID_COL] = name
  path = os.path.join(resultsDir, name, "Structure", f"{name}.json")
  if not os.path.isfile(path):
    print(f"Note: no {path}, {name}'s summary row has scores only")
    return info
  try:
    with open(path) as f:
      js = json.load(f)
  except (OSError, ValueError) as e:
    print(f"Note: could not read {path} for the summary ({type(e).__name__}: {e})")
    return info
  info["Structure"] = str(js.get("Name", "") or "")
  #Class 2 is the one with a second MHC chain; for class 1 MHCb is written as an empty string
  info["MHC_class"] = 2 if chainSequence(js, "MHCb") else 1
  peptide = chainSequence(js, "Peptide")
  info["Peptide"] = peptide
  info["Peptide_length"] = len(peptide) if peptide else ""
  for column, chain, region in SUMMARY_REGIONS:
    info[column] = regionSequence(js, chain, region)
  final = (js.get("Scoring") or {}).get("Final")
  info["Fold_score"] = round(float(final), 4) if isinstance(final, (int, float)) else ""
  return info


def summaryTable(resultsDir, allResults):
  """The run's summary table: what each structure is, then what the models made of it. This
  is what runPrediction returns and saves, so the csv stands on its own - the peptide and
  CDRs are the part a reader needs to tell one row from another."""
  table = inferenceTable(allResults)
  if table.empty:
    return table
  info = pd.DataFrame([structureInfo(resultsDir, n) for n in table[ID_COL]],
                      columns=SUMMARY_INFO)
  return info.merge(table, on=ID_COL, how="left")


#################################################
##############Entry point########################
#################################################


def runPrediction(resultsDir, names=None, featuresFrame=None, featuresCsv=None,
                  annotationCsv=None, helperDir=None, checkpointDir=None, checkpointFile=None,
                  workRoot=None, threshold=THRESHOLD, device=None, batchSize=BATCH_SIZE,
                  modelNames=None, runFeatures=True, runMap=True, keepWork=False, refit=False,
                  summaryCsv=None):
  """Predict interaction for the structures under resultsDir with both pipelines, write
  every model's result and their ensemble into each structure's JSON, and return the summary
  table - what each structure is, followed by every model's probability and call.

  featuresFrame is the feature table the extraction step just wrote (the DataFrame or a path
  to its csv); without it, <resultsDir>/features.csv is read. names defaults to every row of
  that table. Either half can be turned off with runFeatures/runMap - each is reported and
  skipped if its inputs are missing, so one broken half still leaves the other's results.
  The summary is also saved as a csv, to <resultsDir>/SUMMARY_FILE unless summaryCsv names
  another path; pass summaryCsv=False to return the table without writing it."""
  if featuresFrame is None:
    featuresFrame = featuresCsv or os.path.join(resultsDir, "features.csv")
  if isinstance(featuresFrame, str):
    featuresFrame = pd.read_csv(featuresFrame)
  if names is None:
    names = list(featuresFrame[ID_COL])
  featuresFrame = featuresFrame[featuresFrame[ID_COL].isin(set(names))].reset_index(drop=True)

  allResults = {n: {} for n in names}

  if runFeatures:
    try:
      pipelines, featureColumns = trainFeatureModels(
        featuresCsv, annotationCsv, helperDir, modelNames, refit)
      for name, models in predictFeatureModels(featuresFrame, pipelines, featureColumns,
                                               threshold).items():
        allResults.setdefault(name, {}).update(models)
    except Exception as e:
      print(f"Feature model prediction failed, skipping it: {type(e).__name__}: {e}")

  if runMap:
    try:
      for name, models in runMapPrediction(resultsDir, names, workRoot, checkpointDir,
                                           checkpointFile, threshold, device, batchSize,
                                           keepWork).items():
        allResults.setdefault(name, {}).update(models)
    except Exception as e:
      print(f"Map model prediction failed, skipping it: {type(e).__name__}: {e}")

  for name, models in allResults.items():
    if not models:
      print(f"Note: no model produced a prediction for {name}")
      continue
    ensembles = ensembleResults(models, threshold)
    writeInference(resultsDir, name, models, ensembles)
    models.update(ensembles)

  table = summaryTable(resultsDir, allResults)
  predicted = sum(1 for models in allResults.values() if models)
  print(f"Wrote Inference for {predicted} of {len(names)} structure(s) "
        f"from {max((len(m) for m in allResults.values()), default=0)} model(s)")

  if summaryCsv is not False and not table.empty:
    path = summaryCsv or os.path.join(resultsDir, SUMMARY_FILE)
    folder = os.path.dirname(path)
    if folder:
      os.makedirs(folder, exist_ok=True)
    table.to_csv(path, index=False)
    print(f"Saved the summary of {table.shape[0]} structure(s) to {path}")
  return table

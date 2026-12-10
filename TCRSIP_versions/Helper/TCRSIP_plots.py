#TCRSIP_plots.py - every function that writes an image into Results/<name>/Plot/.
#
#Pulled out of TCRSIP_structure.py and the notebook's "Functions" cell so the plot
#code lives in one place. Like the other helpers this file has no imports of its
#own: it is exec'd into the notebook's namespace and uses what the notebook
#imported (os, json, numpy as np, matplotlib.pyplot as plt, MDAnalysis as mda,
#Bio.PDB) plus transformCOMs/transformStructure from TCRSIP_structure.py, so that
#helper has to be loaded first.
#
#The one entry point the notebook calls is makePlots(name, resultDir); it runs
#after the feature-extraction step, so anything written into the JSON by
#extractStructureFeatures is available to plot.
#
#Output layout, all under Results/<name>/Plot/:
#  contact.png          heatmap of Contact/contact.csv
#  structure_flat.jpg   flattened CA backbone, coloured per chain
#  COM_flat.png         the same backbone with every component centre of mass
#  Scores/<slug>.png    one square plot per Components/Scores criterion, shown
#                       on the score cards in the dashboard's Components sub-tab

#################################################
##############Contact map########################
#################################################


def getResidueChains(file):
  #Chain id of every residue in the same order/filter as getContact (one entry per contact map row)
  parser = Bio.PDB.PDBParser(QUIET = True)
  structure = parser.get_structure("chains", file)
  return [r.get_parent().id for r in structure.get_residues() if r.get_id()[0] == " "]

def jsonToArrays(value):
  #Recursively turn the numeric lists of a json loaded from disk (e.g. COM coordinates) back into numpy arrays,
  #as setupJSON returns them, so plotComponents can do vector math on them
  if isinstance(value, dict):
    return {k: jsonToArrays(v) for k, v in value.items()}
  if isinstance(value, list):
    if len(value) > 0 and all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in value):
      return np.array(value, dtype=float)
    return [jsonToArrays(v) for v in value]
  return value

def plotContactMap(contact, outfile, chains=None, title=None, max_dist=30):
  #Save the CA-CA distance map as a heatmap png: short distances (contacts) dark, long distances light.
  #Distances above max_dist (Angstrom) share the lightest colour so the contacts stand out; missing CA = gray.
  #If chains (per-residue chain ids, see getResidueChains) is given, chain boundaries are drawn and labelled.
  chain_names = {'A': 'MHCa','B': 'MHCb','C': 'Peptide','D': 'TCRa','E': 'TCRb'}
  cmap = plt.get_cmap('Blues_r').copy()
  cmap.set_bad('#d9d9d9')
  fig, ax = plt.subplots(figsize=(8, 7), dpi=150)
  im = ax.imshow(np.ma.masked_invalid(contact), cmap=cmap, vmin=0, vmax=max_dist, interpolation='nearest')
  cbar = fig.colorbar(im, ax=ax, extend='max', fraction=0.046, pad=0.04)
  cbar.set_label('CA-CA distance (Å)')
  if chains is not None and len(chains) == contact.shape[0]:
    #Find the start of each chain block
    starts = [0] + [i for i in range(1, len(chains)) if chains[i] != chains[i-1]]
    ends = starts[1:] + [len(chains)]
    for b in starts[1:]:
      ax.axhline(b - 0.5, color='#555555', linewidth=0.6)
      ax.axvline(b - 0.5, color='#555555', linewidth=0.6)
    centers = [(a + b - 1) / 2 for a, b in zip(starts, ends)]
    labels = [chain_names.get(chains[a], chains[a]) for a in starts]
    ax.set_xticks(centers)
    ax.set_xticklabels(labels, rotation=45, ha='right')
    ax.set_yticks(centers)
    ax.set_yticklabels(labels)
    ax.tick_params(length=0)
  else:
    ax.set_xlabel('Residue')
    ax.set_ylabel('Residue')
  if title:
    ax.set_title(title)
  fig.tight_layout()
  fig.savefig(outfile)
  plt.close(fig)

#################################################
##########Backbone and centre-of-mass plots######
#################################################


def flattenPoints(d, prefix=""):
    # Recursively walks a nested dict of points (arbitrary depth) and returns a flat {label: point} dict,
    # joining nested keys with "_" to build each label
    points = {}
    for key, value in d.items():
        label = key if not prefix else f"{prefix}_{key}"
        if isinstance(value, dict):
            points.update(flattenPoints(value, label))
        else:
            points[label] = value
    return points


def flattenRadii(bounding, prefix=""):
    # Recursively walks Components/Bounding and returns a flat {label: radius} dict of every
    # bounding sphere, joining nested keys with "_" the same way flattenPoints does
    # (so the whole TCR is "TCR" but the peptide is "Peptide_Peptide").
    # MDAnalysis bsphere() returns (radius, centre), so the radius is Sphere[0].
    radii = {}
    for key, value in bounding.items():
        if not isinstance(value, dict):
            continue
        label = f"{prefix}_{key}" if prefix else key
        if "Sphere" in value:
            radii[label] = float(value["Sphere"][0])
        else:
            radii.update(flattenRadii(value, label))
    return radii


def flattenSphereCentres(bounding, prefix=""):
    # As flattenRadii, but returns the sphere centres, so they can be put through
    # transformCOMs along with the centres of mass.
    centres = {}
    for key, value in bounding.items():
        if not isinstance(value, dict):
            continue
        label = f"{prefix}_{key}" if prefix else key
        if "Sphere" in value:
            centres[label] = np.asarray(value["Sphere"][1], dtype=float)
        else:
            centres.update(flattenSphereCentres(value, label))
    return centres


def flattenSegments(segments, prefix=""):
    # Recursively walks Components/Segments and returns a flat {label: (2, 3) endpoints}
    # dict, joining nested keys with "_" the way flattenPoints does
    # (so the peptide is "Peptide_Peptide" and the MHC helices are "MHCa_MHCha"/"MHCa_MHChb").
    flat = {}
    for key, value in segments.items():
        label = f"{prefix}_{key}" if prefix else key
        if isinstance(value, dict):
            flat.update(flattenSegments(value, label))
        else:
            flat[label] = np.asarray(value, dtype=float)
    return flat


def getSegment(flatSegments, name):
    # A segment from a flattened dict by its own name, whatever it is nested under:
    # MHChb sits under MHCa for class I structures and under MHCb for class II.
    # Returns None if it is not there.
    if name in flatSegments:
        return flatSegments[name]
    for label, segment in flatSegments.items():
        if label.rsplit("_", 1)[-1] == name:
            return segment
    return None


def transformSegments(flatSegments, t, y=None, x=None):
    # Translates both endpoints of every segment by t and applies the same y/x
    # axis-alignment rotation as transformCOMs, so segments and centres of mass
    # built with the same t/y/x end up in the same frame.
    rot = _direction_alignment_rotation(y=y, x=x)
    return {label: rot.apply(segment + t) for label, segment in flatSegments.items()}


AXES = {"x": np.array([1.0, 0.0, 0.0]),
        "y": np.array([0.0, 1.0, 0.0]),
        "z": np.array([0.0, 0.0, 1.0])}


def axisAlignmentRotation(*pairs):
    """
    Rotation that puts the first (vector, axis) pair exactly onto its axis, then
    spends the twist left about that axis bringing the next pair as close to its
    own axis as it can - the same construction as _direction_alignment_rotation
    in TCRSIP_structure.py, but for any pair of axes rather than only y then x.

    pairs: (vector, axis name) tuples, e.g. ((zdir, "z"), (ydir, "y")).
    A pair whose vector is None, zero-length or non-finite is skipped, so a
    chain missing from the structure just leaves that axis unconstrained.
    """
    rot = Rotation.identity()
    primary_target = None

    for vec, axis in pairs:
        if vec is None:
            continue
        target = AXES[axis]
        vec = np.asarray(vec, dtype=float)
        norm = np.linalg.norm(vec)
        if not np.isfinite(norm) or norm < 1e-8:
            continue
        current = rot.apply(vec / norm)

        if primary_target is None:
            step, _ = Rotation.align_vectors([target], [current])
            rot = step * rot
            primary_target = target
            continue

        #Only the component perpendicular to the already-fixed axis can still move.
        fixed = primary_target
        current_perp = current - np.dot(current, fixed) * fixed
        target_perp = target - np.dot(target, fixed) * fixed
        norm_c = np.linalg.norm(current_perp)
        norm_t = np.linalg.norm(target_perp)
        if not np.isfinite(norm_c) or norm_c < 1e-8 or norm_t < 1e-8:
            continue
        current_perp /= norm_c
        target_perp /= norm_t
        angle = np.arctan2(np.dot(np.cross(current_perp, target_perp), fixed),
                           np.dot(current_perp, target_perp))
        rot = Rotation.from_rotvec(angle * fixed) * rot

    return rot


def orientSegment(segment, reference):
    # Returns segment with its endpoints ordered to run the same way as reference.
    # The MHC helices are stored running in opposite directions, so averaging or
    # comparing them endpoint-by-endpoint needs them pointed the same way first.
    if segment is None or reference is None:
        return segment
    if np.dot(segment[1] - segment[0], reference[1] - reference[0]) < 0:
        return segment[::-1]
    return segment


def rotateChainLines(u, t, rot):
    # Translates every CA atom position by t, applies rot, and groups the resulting
    # backbone trace by chain. Takes a ready-made rotation so a plot can use a frame
    # built from axes other than y/x.
    chain_dict = {"A": "MHCa", "B": "MHCb", "C": "Peptide", "D": "TCRa", "E": "TCRb"}
    utrans = u.copy()
    utrans.atoms.positions = rot.apply(utrans.atoms.positions + t)
    lines = {}
    for chain_id, name in chain_dict.items():
        ca = utrans.select_atoms(f"segid {chain_id} and name CA")
        if len(ca) > 0:
            lines[name] = ca.positions
    return lines


def getChainLines(u, t, y, x):
    # The backbone trace per chain, in the same frame as transformCOMs(t, y, x).
    return rotateChainLines(u, t, _direction_alignment_rotation(y=y, x=x))


def repelLabels(fig, ax, labels, max_iter=400, pad=4.0, offset=12.0, leader=8.0):
    """
    Nudge scatter-point labels apart so they do not overlap, then draw a thin
    leader line from each label back to its point. Overlap is resolved in display
    (pixel) space and the final positions are converted back to data coordinates,
    so it behaves the same whatever the axis scale is. A small hand-rolled stand-in
    for adjustText, so the notebook needs no extra dependency.

    labels: list of (matplotlib Text, (x, y) anchor in data coordinates)
    pad:    pixels of clear space to keep between two labels
    offset: pixels each label starts away from its own point
    leader: draw a leader line once a label has moved this many pixels
    """
    if not labels:
        return
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    inv = ax.transData.inverted()

    anchors = np.array([ax.transData.transform(a) for _, a in labels], dtype=float)
    #Centre every label on its box so the overlap maths below is exact.
    for text, _ in labels:
        text.set_ha("center")
        text.set_va("center")
    sizes = np.array([[(bb := text.get_window_extent(renderer=renderer)).width, bb.height]
                      for text, _ in labels], dtype=float)
    pos = anchors + offset

    for _ in range(max_iter):
        moved = False
        for i in range(len(pos)):
            for j in range(i + 1, len(pos)):
                dx, dy = pos[j] - pos[i]
                #How far the two boxes overlap along each axis.
                ox = (sizes[i, 0] + sizes[j, 0]) / 2 + pad - abs(dx)
                oy = (sizes[i, 1] + sizes[j, 1]) / 2 + pad - abs(dy)
                if ox <= 0 or oy <= 0:
                    continue   #boxes are already clear of each other
                moved = True
                #Separate along whichever axis needs the smaller relative shift.
                if ox / (sizes[i, 0] + sizes[j, 0] + pad) <= oy / (sizes[i, 1] + sizes[j, 1] + pad):
                    step = ox / 2 * (1.0 if dx >= 0 else -1.0)
                    pos[i, 0] -= step
                    pos[j, 0] += step
                else:
                    step = oy / 2 * (1.0 if dy >= 0 else -1.0)
                    pos[i, 1] -= step
                    pos[j, 1] += step
        if not moved:
            break

    for (text, _), p, a in zip(labels, pos, anchors):
        text.set_position(inv.transform(p))
        if np.hypot(*(p - a)) > leader:
            ax.annotate("", xy=inv.transform(a), xytext=inv.transform(p),
                        arrowprops=dict(arrowstyle="-", linewidth=0.5,
                                        color="#999999", shrinkA=2, shrinkB=0))


def plotComponents(jsdat, u, plotDir):
    # Takes every COM point (not just the top-level ['COM'] entries) from jsdat['Components']['COM'],
    # and every chain's CA backbone, and transforms them the same way scoreComponents does (peptide at
    # origin, TCR pointing +y, MHCa->MHCb direction pointing +x). Saves a standalone 2D (x,y) line plot of
    # the backbone (colored per chain) as structure_flat.jpg, and a COM scatter plot to plotDir with the
    # same backbone lines overlaid at 30% opacity.
    comps = jsdat["Components"]["COM"]
    seg = jsdat["Components"]["Segments"]

    pep = comps["Peptide"]["COM"]
    tcr = comps["TCR"]["COM"]
    mhcha = comps["MHCa"]["MHCha"]
    try:
        mhchb = comps["MHCa"]["MHChb"]
    except:
        mhchb = comps["MHCb"]["MHChb"]
    xdir = mhchb - mhcha
    transCOM = transformCOMs(comps, -pep, y = tcr - pep, x = xdir)
    points = flattenPoints(transCOM)
    lines = getChainLines(u, -pep, y = tcr - pep, x = xdir)

    # Returns the list of files written.
    # Standalone line plot of the transformed CA backbone, colored per chain
    fig, ax = plt.subplots()
    for name, pos in lines.items():
        ax.plot(pos[:, 0], pos[:, 1], label=name, linewidth=4)
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.legend()
    structFile = os.path.join(plotDir, "structure_flat.jpg")
    fig.savefig(structFile)
    plt.close(fig)

    # COM scatter plot with the same backbone lines overlaid at 30% opacity.
    # No frame, axes or tick labels: this is read as a shape, not off a scale.
    fig, ax = plt.subplots(figsize=(8, 6))
    for name, pos in lines.items():
        ax.plot(pos[:, 0], pos[:, 1], alpha=0.3, label=name, linewidth=4)
    texts = []
    for label, point in points.items():
        if np.any(np.isnan(point)):
            continue
        ax.scatter(point[0], point[1], zorder=3)
        texts.append((ax.text(point[0], point[1], label, fontsize=7, zorder=4),
                      (point[0], point[1])))

    ax.set_axis_off()
    ax.margins(0.15)   #room for the labels pushed outside the points
    ax.legend(frameon=False, fontsize=8)
    repelLabels(fig, ax, texts)

    comFile = os.path.join(plotDir, "COM_flat.png")
    fig.savefig(comFile, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)

    return [structFile, comFile]

#################################################
#########Component score plots###################
#################################################
#One square plot per key of Components/Scores, drawn on the score cards in the
#dashboard's Components sub-tab. Each function below is a stub that draws the
#score's name and value - fill in the real geometry per plot.
#
#Every one is called as fn(ctx, ax) where ax is a square matplotlib Axes and ctx
#is the dict buildPlotContext() returns, so a plot can reach whatever it needs
#without recomputing it. ctx holds:
#  name        structure name
#  jsdat       the whole JSON, numeric lists already turned back into arrays
#  universe    the MDAnalysis Universe of the complex
#  comps       jsdat["Components"]["COM"]   (untransformed centres of mass)
#  segments    jsdat["Components"]["Segments"]
#  compactness jsdat["Components"]["Compactness"]  (fraction within 10/20/30/40 A)
#  scores      jsdat["Components"]["Scores"]
#  transCOM    centres of mass in the frame scoreComponents() scores in:
#              peptide at the origin, TCR towards +y, MHCha->MHChb towards +x
#  points      transCOM flattened to {label: xyz}
#  lines       {chain: CA positions} in that same frame
#  radii       {label: bounding-sphere radius} from Components/Bounding, labelled
#              the way points is (the whole TCR is "TCR", the peptide is
#              "Peptide_Peptide"); radii do not change under the transform
#  sphereCentres  the matching bounding-sphere centres, in the same frame
#
#To add a criterion, write the function and add it to SCORE_PLOTS.


def _scorePlotStub(ctx, ax, title):
    """Placeholder panel: the criterion's name and its value, pending a real plot."""
    value = ctx["scores"].get(title, None)
    try:
        shown = f"{float(value):.2f}"
    except (TypeError, ValueError):
        shown = "n/a"
    ax.text(0.5, 0.62, title, ha="center", va="center", fontsize=7, wrap=True)
    ax.text(0.5, 0.34, shown, ha="center", va="center", fontsize=14, fontweight="bold")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_axis_off()


#Colour per component, shared by the score plots so they read as one set.
COMPONENT_COLOURS = {
    "MHC":     "#4878d0",
    "MHCa":    "#4878d0",
    "MHCb":    "#956cb4",
    "MHCha":   "#4878d0",
    "MHChb":   "#956cb4",
    "Peptide": "#ee854a",
    "TCR":     "#6acc64",
    "TCRa":    "#6acc64",
    "TCRb":    "#6acc64",
    "arrow":   "#d62728",
}


def plotPeptidePosition(ctx, ax):
    """
    scoreComponents step 2: with the peptide at the origin, the MHC centre should
    sit below it in y and the TCR centre above it.

    Each component is drawn in the x-y plane as a circle centred on its
    transformed centre of mass, with the radius of its bounding sphere, so how
    far the three overlap is visible as well as where their centres fall.
    """
    #(legend label, centre-of-mass key in ctx["points"], radius key in ctx["radii"])
    components = [
        ("MHC",     "MHC_COM",     "MHC"),
        ("Peptide", "Peptide_COM", "Peptide_Peptide"),
        ("TCR",     "TCR_COM",     "TCR"),
    ]
    for label, comKey, radiusKey in components:
        centre = ctx["points"].get(comKey)
        radius = ctx["radii"].get(radiusKey)
        if centre is None or radius is None or np.any(np.isnan(centre)):
            continue
        colour = COMPONENT_COLOURS.get(label, "#888888")
        xy = (centre[0], centre[1])
        ax.add_patch(plt.Circle(xy, radius, facecolor=colour, alpha=0.15, zorder=2))
        ax.add_patch(plt.Circle(xy, radius, fill=False, edgecolor=colour,
                                linewidth=1.5, zorder=3))
        ax.plot(*xy, marker="o", markersize=5, color=colour, label=label, zorder=4)

    #The height the score compares the MHC and TCR centres against: the MHC centre
    #should fall below this line and the TCR centre above it. The transform puts
    #the peptide at the origin, so this is y = 0, but it is read off the peptide
    #centre rather than assumed.
    pepCOM = ctx["points"].get("Peptide_COM")
    if pepCOM is not None and not np.isnan(pepCOM[1]):
        ax.axhline(pepCOM[1], color=COMPONENT_COLOURS["Peptide"],
                   linewidth=1.0, linestyle="--", zorder=1)
    ax.axvline(0, color="#999999", linewidth=0.6, zorder=1)
    ax.set_xlim(-50, 50)
    ax.set_ylim(-50, 100)
    ax.set_aspect("equal")
    #Ticks stay inside the limits: set_xticks/set_yticks widen the axis to fit any
    #tick outside it, which would quietly undo set_xlim/set_ylim above.
    ax.set_xticks([-50, -25, 0, 25, 50])
    ax.set_yticks([-50, 0, 50, 100])
    ax.tick_params(labelsize=6, length=2)
    ax.set_xlabel("X", fontsize=7)
    ax.set_ylabel("Y", fontsize=7)
    ax.legend(fontsize=6, loc="upper right", frameon=False)


def plotPeptideHorizontal(ctx, ax):
    """
    scoreComponents step 3: the two MHC helices should sit on opposite sides of
    the peptide in x, so the peptide lies in the groove between them.

    Drawn from Components/Segments rather than the centres of mass, in a frame of
    this plot's own: centred on the peptide, y along the peptide segment and x
    along the vector from the middle of MHCha to the middle of MHChb. That is not
    the frame ctx["points"] is in (there y runs peptide -> TCR), so the segments
    are transformed here rather than taken from the context.
    """
    segments = flattenSegments(ctx["segments"])
    pepSeg   = getSegment(segments, "Peptide")
    haSeg    = getSegment(segments, "MHCha")
    hbSeg    = getSegment(segments, "MHChb")
    if pepSeg is None or haSeg is None or hbSeg is None:
        _scorePlotStub(ctx, ax, "Peptide horizontal")
        return

    #Centre on the peptide, y along the peptide segment, x from MHCha to MHChb.
    centre = ctx["comps"]["Peptide"]["COM"]
    ydir   = pepSeg[1] - pepSeg[0]
    xdir   = hbSeg.mean(axis=0) - haSeg.mean(axis=0)
    placed = transformSegments(segments, -centre, y=ydir, x=xdir)

    #(segment, line width) - the two MHC helices drawn heavier than the peptide.
    for label, width in [("MHCha", 5.0), ("MHChb", 5.0), ("Peptide", 2.5)]:
        segment = getSegment(placed, label)
        if segment is None or np.any(np.isnan(segment)):
            continue
        colour = COMPONENT_COLOURS.get(label, "#888888")
        ax.plot(segment[:, 0], segment[:, 1], color=colour, linewidth=width,
                solid_capstyle="round", label=label, zorder=3)

    #The peptide is at the origin, so x = 0 is the line the two helices should
    #fall on opposite sides of.
    ax.axhline(0, color="#999999", linewidth=0.6, zorder=1)
    ax.axvline(0, color="#999999", linewidth=0.6, zorder=1)
    #Wider on the +x side so the legend sits clear of the segments.
    ax.set_xlim(-10, 30)
    ax.set_aspect("equal")
    ax.tick_params(labelsize=6, length=2)
    ax.set_xlabel("X", fontsize=7)
    ax.set_ylabel("Y", fontsize=7)
    ax.legend(fontsize=6, loc="upper right", frameon=False)


def plotMHCOrientation(ctx, ax, arrow=25.0):
    """
    scoreComponents step 4: the MHC should face the peptide, i.e. the direction
    from the MHC centre towards the TCR should run the same way as the direction
    from the MHC centre up to its binding groove.

    Frame of this plot's own: centred on the MHC centre of mass, z along the
    average of the MHCha and MHChb segments (the groove axis) and y from the MHC
    centre to the middle of that average segment (so the groove is "up"). Viewed
    down z, in the x-y plane, the arrow towards the TCR should therefore point up.

    arrow is the drawn length of that direction in Angstrom; only its direction
    carries meaning, the TCR centre itself is far outside the view.
    """
    segments = flattenSegments(ctx["segments"])
    haSeg    = getSegment(segments, "MHCha")
    hbSeg    = getSegment(segments, "MHChb")
    mhcCOM   = ctx["comps"].get("MHC", {}).get("COM")
    tcrCOM   = ctx["comps"].get("TCR", {}).get("COM")
    if haSeg is None or hbSeg is None or mhcCOM is None or np.any(np.isnan(mhcCOM)):
        _scorePlotStub(ctx, ax, "MHC orientation")
        return

    #The two helices are stored running in opposite directions, so MHChb is turned
    #round before averaging or the mean segment is meaningless.
    avgSeg = (haSeg + orientSegment(hbSeg, haSeg)) / 2.0

    #Sign convention: the y-defining vector runs from the middle of the average
    #segment to the MHC centre, which draws the complex groove-up. Taken the other
    #way round the whole view is upside down, because the midpoint of the fitted
    #helix segments falls on the opposite side of the MHC centre from the helices'
    #own centres of mass - about 137 degrees apart on the test structures.
    rot = axisAlignmentRotation((avgSeg[1] - avgSeg[0], "z"),
                                (mhcCOM - avgSeg.mean(axis=0), "y"))
    lines = rotateChainLines(ctx["universe"], -mhcCOM, rot)

    #The MHC chains solid, the peptide and the TCR over them at a quarter opacity.
    for name, alpha in [("MHCa", 1.0), ("MHCb", 1.0),
                        ("Peptide", 0.25), ("TCRa", 0.25), ("TCRb", 0.25)]:
        trace = lines.get(name)
        if trace is None:
            continue
        ax.plot(trace[:, 0], trace[:, 1], color=COMPONENT_COLOURS.get(name, "#888888"),
                alpha=alpha, linewidth=2.0, label=name, zorder=3)

    #Direction from the MHC centre (the origin here) towards the TCR.
    if tcrCOM is not None and not np.any(np.isnan(tcrCOM)):
        direction = rot.apply(np.asarray(tcrCOM, dtype=float) - mhcCOM)
        norm = np.linalg.norm(direction[:2])
        if np.isfinite(norm) and norm > 1e-8:
            tip = direction[:2] / norm * arrow
            #Drawn as a real line plus a head, so the tip counts towards the
            #autoscaled limits; an annotate on its own would be clipped.
            ax.plot([0, tip[0]], [0, tip[1]], color=COMPONENT_COLOURS["arrow"],
                    linewidth=2.0, label="to TCR", zorder=5)
            ax.annotate("", xy=tuple(tip), xytext=tuple(tip * 0.8),
                        arrowprops=dict(arrowstyle="-|>", linewidth=2.0,
                                        color=COMPONENT_COLOURS["arrow"],
                                        shrinkA=0, shrinkB=0), zorder=5)

    ax.plot(0, 0, marker="o", markersize=5, color="#333333", zorder=4)
    ax.axhline(0, color="#999999", linewidth=0.6, zorder=1)
    ax.axvline(0, color="#999999", linewidth=0.6, zorder=1)
    ax.set_xlim(-25, 25)
    ax.set_ylim(-25, 25)
    ax.set_aspect("equal")
    ax.tick_params(labelsize=6, length=2)
    ax.set_xlabel("X", fontsize=7)
    ax.set_ylabel("Y", fontsize=7)
    ax.legend(fontsize=6, loc="lower left", frameon=False)


#Chain -> (centre-of-mass key in ctx["points"], cut-off in Angstrom). Each chain is
#measured against its own component's centre, the way scoreComponents measures
#compactness.
COMPACTNESS_CUTOFFS = {
    "MHCa":    ("MHC_COM",     25.0),
    "MHCb":    ("MHC_COM",     25.0),
    "Peptide": ("Peptide_COM", 10.0),
    "TCRa":    ("TCR_COM",     35.0),
    "TCRb":    ("TCR_COM",     35.0),
}


def plotCompactness(ctx, ax, alpha=0.1):
    """
    A side view of the complex: peptide at the origin, y towards the TCR and x
    along the peptide segment, so the peptide is seen lengthwise. That is the
    plotComponents frame with its x source swapped from the MHCha->MHChb vector
    to the peptide, so the chains are transformed here rather than taken from
    ctx["lines"].

    Each chain is measured against its own component's centre, with the cut-offs
    in COMPACTNESS_CUTOFFS. Residues inside the cut-off are ghosted at alpha (10%
    by default) and those outside it are drawn solid, so what stands out is the
    part of each chain that falls beyond its cut-off.
    """
    segments = flattenSegments(ctx["segments"])
    pepSeg   = getSegment(segments, "Peptide")
    pepCOM   = ctx["comps"].get("Peptide", {}).get("COM")
    tcrCOM   = ctx["comps"].get("TCR", {}).get("COM")
    if pepSeg is None or pepCOM is None or tcrCOM is None or np.any(np.isnan(pepCOM)):
        _scorePlotStub(ctx, ax, "Compactness")
        return

    rot = axisAlignmentRotation((np.asarray(tcrCOM, dtype=float) - pepCOM, "y"),
                                (pepSeg[1] - pepSeg[0], "x"))
    lines = rotateChainLines(ctx["universe"], -pepCOM, rot)
    #The centres the cut-offs are measured from, in this same frame.
    centres = {}
    for label, group in [("MHC_COM", "MHC"), ("Peptide_COM", "Peptide"), ("TCR_COM", "TCR")]:
        value = ctx["comps"].get(group, {}).get("COM")
        if value is not None:
            centres[label] = rot.apply(np.asarray(value, dtype=float) - pepCOM)

    drew = False
    for chain, (comKey, cutoff) in COMPACTNESS_CUTOFFS.items():
        trace  = lines.get(chain)
        centre = centres.get(comKey)
        if trace is None or centre is None or np.any(np.isnan(centre)):
            continue
        inside = np.linalg.norm(trace - centre, axis=1) <= cutoff
        colour = COMPONENT_COLOURS.get(chain, "#888888")
        #Each half drawn separately, with the other half blanked out; NaN breaks
        #the line there rather than bridging the gap. Only the solid half is
        #labelled, so the legend stays one row per chain.
        for mask, opacity, label in [(inside,  alpha, None),
                                     (~inside, 1.0,   f"{chain} >{cutoff:.0f}A")]:
            if not mask.any():
                continue
            masked = np.where(mask[:, None], trace, np.nan)
            ax.plot(masked[:, 0], masked[:, 1], color=colour, alpha=opacity,
                    linewidth=2.0, label=label, zorder=3)
            drew = True

    if not drew:
        _scorePlotStub(ctx, ax, "Compactness")
        return

    ax.axhline(0, color="#999999", linewidth=0.6, zorder=1)
    ax.axvline(0, color="#999999", linewidth=0.6, zorder=1)
    ax.set_xlim(-80, 40)
    ax.set_aspect("equal")
    ax.tick_params(labelsize=6, length=2)
    ax.set_xlabel("X", fontsize=7)
    ax.set_ylabel("Y", fontsize=7)
    #The traces are nearly transparent, so give the legend solid swatches.
    legend = ax.legend(fontsize=6, loc="upper left", frameon=False)
    for handle in legend.get_lines():
        handle.set_alpha(1.0)


#Scoring key -> (filename stem, plotting function)
SCORE_PLOTS = {
    "Peptide position":   ("peptide_position",   plotPeptidePosition),
    "Peptide horizontal": ("peptide_horizontal", plotPeptideHorizontal),
    "MHC orientation":    ("mhc_orientation",    plotMHCOrientation),
    "Compactness":        ("compactness",        plotCompactness),
}


def buildPlotContext(name, jsdat, u):
    """
    Everything the score plots need, with the centres of mass and the backbone
    already put into the frame scoreComponents() scores in (peptide at the
    origin, TCR towards +y, MHCha->MHChb towards +x).
    """
    comps = jsdat["Components"]["COM"]
    pep   = comps["Peptide"]["COM"]
    tcr   = comps["TCR"]["COM"]
    mhcha = comps["MHCa"]["MHCha"]
    mhchb = comps["MHCa"]["MHChb"] if "MHChb" in comps["MHCa"] else comps["MHCb"]["MHChb"]
    xdir  = mhchb - mhcha
    transCOM = transformCOMs(comps, -pep, y=tcr - pep, x=xdir)
    bounding = jsdat["Components"].get("Bounding", {})
    return {
        "name": name,
        "jsdat": jsdat,
        "universe": u,
        "comps": comps,
        "segments": jsdat["Components"].get("Segments", {}),
        "compactness": jsdat["Components"].get("Compactness", {}),
        "scores": jsdat["Components"].get("Scores", {}),
        "transCOM": transCOM,
        "points": flattenPoints(transCOM),
        "lines": getChainLines(u, -pep, y=tcr - pep, x=xdir),
        "radii": flattenRadii(bounding),
        "sphereCentres": flattenPoints(
            transformCOMs(flattenSphereCentres(bounding), -pep, y=tcr - pep, x=xdir)
        ),
    }


def plotScores(ctx, plotDir, size=2.4, dpi=150):
    """
    Draw one square plot per Components/Scores criterion into Plot/Scores/.
    A criterion with no entry in SCORE_PLOTS, or whose plot raises, is skipped
    rather than stopping the rest.
    """
    scoreDir = os.path.join(plotDir, "Scores")
    os.makedirs(scoreDir, exist_ok=True)
    written = []
    for key, value in ctx["scores"].items():
        if key not in SCORE_PLOTS:
            continue
        slug, fn = SCORE_PLOTS[key]
        fig, ax = plt.subplots(figsize=(size, size), dpi=dpi)
        try:
            #Each plot sets up its own axes; the stub hides them.
            fn(ctx, ax)
            outfile = os.path.join(scoreDir, f"{slug}.png")
            fig.savefig(outfile, bbox_inches="tight", pad_inches=0.04)
            written.append(outfile)
        except Exception as e:
            print(f"Error plotting score '{key}': {e}")
        finally:
            plt.close(fig)
    return written


#################################################
##############Entry point########################
#################################################


def makePlots(name, resultDir, contact=None):
    """
    Write every plot for one structure. Call this after extractStructureFeatures,
    so the JSON it reads already carries the "Features" block.

    resultDir is Results/<name>. contact is the CA-CA distance matrix; if it is
    not passed it is read back from Contact/contact.csv. Returns the list of
    files written.
    """
    structDir = os.path.join(resultDir, "Structure")
    infile    = os.path.join(structDir, f"{name}.pdb")
    plotDir   = os.path.join(resultDir, "Plot")
    os.makedirs(plotDir, exist_ok=True)
    written = []

    #Contact map, from Contact/contact.csv unless the caller already has it
    if contact is None:
        contactFile = os.path.join(resultDir, "Contact", "contact.csv")
        if os.path.exists(contactFile):
            contact = pd.read_csv(contactFile, index_col=0).to_numpy()
    if contact is not None:
        outfile = os.path.join(plotDir, "contact.png")
        plotContactMap(contact, outfile, chains=getResidueChains(infile),
                       title=f"{name} contact map")
        written.append(outfile)

    #Backbone, centres of mass and the per-score plots
    with open(os.path.join(structDir, f"{name}.json")) as fh:
        jsdat = jsonToArrays(json.load(fh))
    u = mda.Universe(infile, dt=1)
    written += plotComponents(jsdat, u, plotDir)
    written += plotScores(buildPlotContext(name, jsdat, u), plotDir)
    return written

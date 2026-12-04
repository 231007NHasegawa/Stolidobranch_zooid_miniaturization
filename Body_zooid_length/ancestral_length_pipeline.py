
#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Ancestral body/zooid length analysis pipeline
==============================================

Input measurements are raw lengths in mm. The pipeline applies ln(length)
before passing continuous traits to BayesTraits. Back-transformed summaries
are reported in mm.

BayesTraits V4, Continuous Random Walk (Model A).

Step 1: PGLS and descriptive statistics.
Step 2: Estimate evolutionary model parameters (missing data: "-").
Step 3: Five ancestral-size MCMC runs (missing data: "?").
Step 4: EAPs, credible intervals and MCMC diagnostics.
Step 5: Compare ancestral lengths with the extant focal-clade mean.
Step 6: Branch-specific changes and figure/supplementary exports.
Step 7: BM1, BMS and OU1 model sensitivity.
Step 8: BI versus BM1 consistency.
Step 9: Comparison of ancestral lengths and branch changes among models.

Node numbering:
    N01 = root.
    Subsequent nodes are sorted by cumulative branch
    length from the root.
    Ties: topological depth, then descendant taxon names.

Examples:
    python3 ancestral_length_pipeline.py --bt ./BayesTraitsV4
    python3 ancestral_length_pipeline.py --step 2 --bt ./BayesTraitsV4
    python3 ancestral_length_pipeline.py --step 3 --bt ./BayesTraitsV4
    python3 ancestral_length_pipeline.py --step 4
    python3 ancestral_length_pipeline.py --from-step 5
    python3 ancestral_length_pipeline.py --steps 1,4

Required:
    numpy
    pandas
    biopython
    arviz
"""

import argparse
import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

import arviz as az
import numpy as np
import pandas as pd
from Bio import Phylo


# ============================================================
# Configuration
# ============================================================

ITERATIONS = 100_000_000
BURNIN = 25_000_000
SAMPLE = 1_000

SEEDS = [12345, 67890, 24680, 13579, 97531]

EXPECTED_DRAWS = (ITERATIONS - BURNIN) // SAMPLE

MODEL_FILENAME = "SizeModels.bin"

DEFAULT_TARGET_CLADE_TAXA = [
    "Botrylloides_sp",
    "Botrylloides_violaceus",
    "Botrylloides_diegensis",
    "Botryllus_schlosseri",
    "Symplegma_systematica",
    "Distomus_variolosus",
    "Stolonica_socialis",
    "Eusynstyela_tincta",
    "Eusynstyela_latericius",
    "Eusynstyela_misakiensis",
]

STAGE_NAMES = {
    1: "PGLS and lineage sensitivity",
    2: "Model estimation",
    3: "Five independent ancestral-size MCMC runs",
    4: "Ancestral-size summaries and diagnostics",
    5: "Comparison with extant focal-clade mean",
    6: "Branch-specific evolutionary changes and figure export",
    7: "BM1, BMS and OU1 model sensitivity",
    8: "BM-MCMC versus BM1 consistency check",
    9: "Comparison of ancestral lengths and branch changes among models",
}


# ============================================================
# General utilities
# ============================================================

def sha256(path):
    h = hashlib.sha256()

    with open(path, "rb") as handle:
        for block in iter(
            lambda: handle.read(1024 * 1024), b""
        ):
            h.update(block)

    return h.hexdigest()


def write_json(path, obj):
    Path(path).write_text(
        json.dumps(
            obj,
            indent=2,
            ensure_ascii=False
        ),
        encoding="utf-8"
    )


def read_json(path):
    return json.loads(
        Path(path).read_text(encoding="utf-8")
    )


def write_csv(path, rows, columns=None):
    path = Path(path)

    if columns is None:
        if not rows:
            raise ValueError(
                f"No rows available for {path}"
            )
        columns = list(rows[0])

    with path.open(
        "w",
        newline="",
        encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns
        )
        writer.writeheader()
        writer.writerows(rows)


def require_files(*paths):
    for path in paths:
        if not Path(path).is_file():
            raise FileNotFoundError(
                f"Required file not found: {path}"
            )


def new_stage_directory(path):
    path = Path(path)

    if path.exists() and any(path.iterdir()):
        raise FileExistsError(
            f"Output already exists: {path}\n"
            "This step will not overwrite existing results."
        )

    path.mkdir(parents=True, exist_ok=True)


def backup_directory(path):
    """
    Preserve old or incomplete outputs instead of deleting them.
    """
    path = Path(path)

    if not path.exists():
        return None

    number = 1

    while True:
        target = path.with_name(
            f"{path.name}_previous_{number:02d}"
        )
        if not target.exists():
            break
        number += 1

    path.rename(target)

    print(
        f"Previous output preserved: {target}",
        flush=True
    )

    return target


def check_hashes(manifest, args):
    if manifest["tree_sha256"] != sha256(args.tree):
        raise ValueError(
            "Tree file differs from the previous stage"
        )

    if (
        manifest["source_traits_sha256"]
        != sha256(args.traits)
    ):
        raise ValueError(
            "Trait input differs from the previous stage"
        )


def summarize(x):
    x = np.asarray(x, dtype=float).ravel()

    if x.size == 0:
        raise ValueError("Empty posterior sample")

    if not np.isfinite(x).all():
        raise ValueError(
            "Nonfinite posterior estimates detected"
        )

    q = np.quantile(
        x,
        [0.025, 0.25, 0.5, 0.75, 0.975]
    )

    return {
        "Mean": float(np.mean(x)),
        "Median": float(q[2]),
        "Q1": float(q[1]),
        "Q3": float(q[3]),
        "Lower95": float(q[0]),
        "Upper95": float(q[4]),
    }


def stage_path(args, number):
    return args.output / f"step{number}"


# ============================================================
# Tree processing
# ============================================================

def read_tree(path):
    tree = Phylo.read(str(path), "nexus")

    if not tree.rooted:
        raise ValueError(
            "A rooted phylogenetic tree is required"
        )

    tips = tree.get_terminals()
    names = [tip.name for tip in tips]

    if (
        any(name is None for name in names)
        or len(names) != len(set(names))
    ):
        raise ValueError(
            "Tip names must be unique and nonempty"
        )

    for node in tree.find_clades():
        if not node.is_terminal():
            if len(node.clades) < 2:
                raise ValueError(
                    "Unary internal node detected"
                )

        if node is not tree.root:
            value = node.branch_length

            if (
                value is None
                or not math.isfinite(value)
                or value < 0
            ):
                raise ValueError(
                    "Invalid branch length"
                )

    return tree


def index_tree(tree):
    """
    Assign N01... by increasing root-to-node distance.
    """

    parents = {}
    levels = {tree.root: 0}

    for node in tree.find_clades(order="preorder"):
        for child in node.clades:
            parents[child] = node
            levels[child] = levels[node] + 1

    distances = tree.depths()

    descendants = {}

    for node in tree.find_clades():
        descendants[node] = tuple(
            sorted(
                tip.name
                for tip in node.get_terminals()
            )
        )

    internal = [
        node
        for node in tree.find_clades(order="preorder")
        if not node.is_terminal()
    ]

    internal.sort(
        key=lambda node: (
            distances[node],
            levels[node],
            descendants[node],
        )
    )

    width = max(
        2,
        len(str(len(internal)))
    )

    node_ids = {
        node: f"N{i:0{width}d}"
        for i, node in enumerate(internal, 1)
    }

    if node_ids[tree.root] != "N01":
        raise ValueError(
            "The root must be assigned N01"
        )

    tips = {
        tip.name: tip
        for tip in tree.get_terminals()
    }

    return {
        "internal": internal,
        "parents": parents,
        "levels": levels,
        "distances": distances,
        "descendants": descendants,
        "node_ids": node_ids,
        "tips": tips,
    }


def node_name(node, index):
    if node.is_terminal():
        return node.name

    return index["node_ids"][node]


# ============================================================
# Trait processing
# ============================================================

def read_traits(path, tree):
    """
    Read raw body/zooid lengths in mm and transform them using natural logarithms.

    Supported missing markers:
        -
        ?
        NA
        NaN

    Returned values are on the natural-log scale; raw measurements are preserved in the source file.
    """

    tip_names = {
        tip.name
        for tip in tree.get_terminals()
    }

    values = {}

    with open(path, encoding="utf-8") as handle:
        for line_number, raw in enumerate(handle, 1):
            line = raw.strip()

            if not line or line.startswith("#"):
                continue

            fields = line.split()

            if len(fields) != 2:
                raise ValueError(
                    f"Expected two columns at line "
                    f"{line_number}"
                )

            taxon, value = fields

            if taxon not in tip_names:
                raise ValueError(
                    f"Unknown taxon: {taxon}"
                )

            if taxon in values:
                raise ValueError(
                    f"Duplicated taxon: {taxon}"
                )

            if value.upper() in {
                "-", "?", "NA", "NAN"
            }:
                values[taxon] = None
            else:
                number = float(value)

                if not math.isfinite(number):
                    raise ValueError(
                        f"Nonfinite value for {taxon}"
                    )

                if number <= 0:
                    raise ValueError(
                        f"Length must be positive for {taxon}: {number}"
                    )

                values[taxon] = math.log(number)

    if set(values) != tip_names:
        missing = tip_names - set(values)

        raise ValueError(
            f"Missing taxa: {sorted(missing)}"
        )

    if all(value is None for value in values.values()):
        raise ValueError(
            "No observed trait values"
        )

    return values


def write_bayestraits_traits(path, values, missing_code):
    """
    Generate a BayesTraits input file.

    Step 2: missing_code="-"
    Step 3: missing_code="?"
    """

    if missing_code not in {"-", "?"}:
        raise ValueError(
            "Invalid missing-data code"
        )

    with open(
        path,
        "w",
        encoding="utf-8"
    ) as handle:

        for taxon, value in values.items():

            if value is None:
                output = missing_code
            else:
                output = format(value, ".17g")

            handle.write(
                f"{taxon}\t{output}\n"
            )


# ============================================================
# Tag generation
# ============================================================

def read_manual_tags(path, tree, index):
    """
    Accept an AddTag definition file.

    A complete old BayesTraits option file containing
    AddTag commands is also accepted.
    """

    assignments = {}
    used_names = set()

    with open(path, encoding="utf-8") as handle:
        lines = handle.readlines()

    for line_number, raw in enumerate(lines, 1):

        fields = raw.split("#", 1)[0].split()

        if not fields:
            continue

        if fields[0].lower() != "addtag":
            continue

        if len(fields) < 4:
            raise ValueError(
                f"Invalid AddTag at line {line_number}"
            )

        tag = fields[1]
        taxa = fields[2:]

        if not re.fullmatch(
            r"[A-Za-z][A-Za-z0-9_]*",
            tag
        ):
            raise ValueError(
                f"Invalid tag name: {tag}"
            )

        if tag in used_names:
            raise ValueError(
                f"Duplicate tag name: {tag}"
            )

        if len(taxa) != len(set(taxa)):
            raise ValueError(
                f"Duplicate taxa in tag {tag}"
            )

        unknown = set(taxa) - set(index["tips"])

        if unknown:
            raise ValueError(
                f"Unknown taxa in {tag}: "
                f"{sorted(unknown)}"
            )

        node = tree.common_ancestor(
            *[
                index["tips"][taxon]
                for taxon in taxa
            ]
        )

        if node.is_terminal():
            raise ValueError(
                f"Tag identifies a terminal: {tag}"
            )

        if node in assignments:
            previous = assignments[node][0]

            raise ValueError(
                f"Tags {previous} and {tag} "
                "identify the same internal node"
            )

        assignments[node] = (tag, taxa)
        used_names.add(tag)

    return assignments


def generate_automatic_tags(index):
    """
    Generate a unique tag for every internal node.

    One taxon from each of two daughter clades is sufficient
    to identify their MRCA.
    """

    assignments = {}

    for node in index["internal"]:

        children = sorted(
            node.clades,
            key=lambda child: index["descendants"][child]
        )

        representatives = [
            index["descendants"][child][0]
            for child in children[:2]
        ]

        tag = index["node_ids"][node]

        assignments[node] = (
            tag,
            representatives
        )

    return assignments


def prepare_tags(args, tree, index):

    tags_file = args.tags_file

    if tags_file is None:
        candidate = Path("node_tags.txt").resolve()

        if candidate.is_file():
            tags_file = candidate

    if tags_file is not None:
        require_files(tags_file)

        assignments = read_manual_tags(
            tags_file,
            tree,
            index
        )

        mode = "manual"

    else:
        assignments = generate_automatic_tags(index)
        mode = "automatic"

    internal = index["internal"]

    if set(assignments) != set(internal):
        missing = set(internal) - set(assignments)

        raise ValueError(
            "Every internal node must have exactly "
            f"one tag. Untagged nodes: {len(missing)}"
        )

    for node, (tag, taxa) in assignments.items():
        actual = tree.common_ancestor(
            *[
                index["tips"][taxon]
                for taxon in taxa
            ]
        )

        if actual is not node:
            raise ValueError(
                f"Incorrect MRCA for tag {tag}"
            )

    return assignments, mode, tags_file


def make_crosswalk(index, assignments):
    rows = []

    for node in index["internal"]:

        tag, selected = assignments[node]
        parent = index["parents"].get(node)

        rows.append({
            "Node_ID": index["node_ids"][node],
            "BayesTraits_tag": tag,
            "Root_distance": index["distances"][node],
            "Depth": index["levels"][node],
            "Parent_Node_ID": (
                index["node_ids"][parent]
                if parent is not None
                else ""
            ),
            "N_descendants": len(
                index["descendants"][node]
            ),
            "Selected_taxa": ";".join(selected),
            "Descendant_taxa": ";".join(
                index["descendants"][node]
            ),
        })

    return rows


# ============================================================
# BayesTraits options
# ============================================================

def make_step1_options():
    """
    Continuous Random Walk, MCMC.
    Missing taxa coded as "-" in the corresponding data.
    """

    return "\n".join([
        "4",
        "2",
        f"Iterations {ITERATIONS}",
        f"BI {BURNIN}",
        "ScaleTrees 0.1",
        f"SaveModels {MODEL_FILENAME}",
        "Run",
        "",
    ])


def make_step2_options(assignments, index, seed):
    """
    Continuous Random Walk, MCMC.
    Missing taxa coded as "?" in the corresponding data.
    """

    lines = [
        "4",
        "2",
        "ScaleTrees 0.1",
        f"LoadModels {MODEL_FILENAME}",
        "",
    ]

    for node in index["internal"]:

        tag, taxa = assignments[node]

        lines.append(
            "AddTag " + tag + " " + " ".join(taxa)
        )

        lines.append(
            f"AddMRCA {tag} {tag}"
        )

        lines.append("")

    lines += [
        f"Iterations {ITERATIONS}",
        f"BI {BURNIN}",
        f"Sample {SAMPLE}",
        f"Seed {seed}",
        "Run",
        "",
    ]

    return "\n".join(lines)


# ============================================================
# BayesTraits execution and log detection
# ============================================================

def execute_bayestraits(
    executable,
    folder,
    tree_file,
    traits_file,
    commands
):
    folder.mkdir(
        parents=True,
        exist_ok=True
    )

    local_tree = folder / tree_file.name
    local_traits = folder / traits_file.name

    if tree_file.resolve() != local_tree.resolve():
        shutil.copy2(tree_file, local_tree)

    if traits_file.resolve() != local_traits.resolve():
        shutil.copy2(traits_file, local_traits)

    command_file = folder / "commands.txt"
    command_file.write_text(
        commands,
        encoding="utf-8"
    )

    terminal_file = folder / "terminal_output.txt"

    with terminal_file.open("w") as handle:
        subprocess.run(
            [
                str(executable.resolve()),
                local_tree.name,
                local_traits.name,
            ],
            input=commands + "\n",
            text=True,
            cwd=folder,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=True,
        )

    terminal_text = terminal_file.read_text(
        encoding="utf-8",
        errors="replace"
    )

    error_patterns = [
        r"Invalid taxa name:",
        r"Unknown command",
        r"Error reading",
        r"Cannot open",
    ]

    for pattern in error_patterns:
        if re.search(
            pattern,
            terminal_text,
            flags=re.IGNORECASE
        ):
            raise RuntimeError(
                "BayesTraits reported an error:\n"
                f"{terminal_file}\n"
                f"Matched: {pattern}"
            )


def find_log_header(path):
    """
    Find the exact ancestral MCMC table header.
    """

    with open(
        path,
        encoding="utf-8",
        errors="replace"
    ) as handle:

        for i, line in enumerate(handle):

            if re.match(
                r"^\s*Iteration(?:\s+)",
                line
            ):
                if "Est " in line:
                    return i

            if i > 5000:
                break

    raise ValueError(
        f"Ancestral log header not found: {path}"
    )


def find_ancestral_log(folder):
    candidates = []

    for path in Path(folder).iterdir():

        if not path.is_file():
            continue

        if not re.search(
            r"\.Log(?:\.txt)?$",
            path.name,
            re.IGNORECASE
        ):
            continue

        try:
            find_log_header(path)
            candidates.append(path)

        except ValueError:
            pass

    if len(candidates) != 1:
        raise ValueError(
            "Expected exactly one ancestral MCMC log "
            f"in {folder}; found {len(candidates)}.\n"
            "Check terminal_output.txt."
        )

    return candidates[0]


# ============================================================
# Stage 2
# ============================================================

def stage2(args):
    print(
        "Stage 2: model estimation",
        flush=True
    )

    tree = read_tree(args.tree)
    traits = read_traits(args.traits, tree)

    output = stage_path(args, 2)
    new_stage_directory(output)

    # Preserve the transformed values as an auditable intermediate file.
    transformed_file = output / "Styelidae_length_ln.txt"
    write_bayestraits_traits(
        transformed_file, traits, missing_code="-"
    )

    # Step 2: unknown sizes are coded as "-".
    traits_file = (
        output / "Styelidae_size_step2.txt"
    )

    write_bayestraits_traits(
        traits_file,
        traits,
        missing_code="-"
    )

    commands = make_step1_options()

    # The tree is copied to the working folder.
    execute_bayestraits(
        args.bt,
        output,
        args.tree,
        traits_file,
        commands
    )

    model_path = output / MODEL_FILENAME

    require_files(model_path)

    if model_path.stat().st_size == 0:
        raise RuntimeError(
            "SizeModels.bin was created but is empty"
        )

    write_json(
        output / "stage2_manifest.json",
        {
            "stage": 2,
            "tree_sha256": sha256(args.tree),
            "source_traits_sha256": sha256(args.traits),
            "step2_traits_sha256": sha256(traits_file),
            "model_sha256": sha256(model_path),
            "model_name": MODEL_FILENAME,
            "iterations": ITERATIONS,
            "burnin": BURNIN,
        }
    )

    print(
        f"Model saved: {model_path}",
        flush=True
    )


# ============================================================
# Stage 3
# ============================================================

def select_model(args):
    if args.model_file is not None:
        model = args.model_file
        require_files(model)
        return model

    folder = stage_path(args, 2)

    manifest_path = (
        folder / "stage2_manifest.json"
    )

    require_files(manifest_path)
    manifest = read_json(manifest_path)

    # Support both the new and earlier manifest format.
    old_tree = manifest.get("tree_sha256")

    old_traits = manifest.get(
        "source_traits_sha256",
        manifest.get("traits_sha256")
    )

    if old_tree != sha256(args.tree):
        raise ValueError(
            "Step 2 and Step 3 use different trees"
        )

    if old_traits != sha256(args.traits):
        raise ValueError(
            "Step 2 and Step 3 use different source trait data"
        )

    model_name = manifest.get(
        "model_name",
        MODEL_FILENAME
    )

    model = folder / model_name
    require_files(model)

    if (
        manifest.get("model_sha256") is not None
        and manifest["model_sha256"] != sha256(model)
    ):
        raise ValueError(
            "Saved model file has changed"
        )

    return model


def stage3(args):
    print(
        "Stage 3: five independent ancestral-size MCMC runs",
        flush=True
    )

    tree = read_tree(args.tree)
    index = index_tree(tree)
    traits = read_traits(args.traits, tree)

    assignments, mode, tags_file = prepare_tags(
        args,
        tree,
        index
    )

    model_path = select_model(args)

    output = stage_path(args, 3)
    manifest_path = output / "stage3_manifest.json"

    crosswalk = make_crosswalk(
        index,
        assignments
    )

    source_hashes = {
        "tree_sha256": sha256(args.tree),
        "source_traits_sha256": sha256(args.traits),
        "model_sha256": sha256(model_path),
        "tag_mode": mode,
        "tags_sha256": (
            sha256(tags_file)
            if tags_file is not None
            else None
        ),
        "seeds": list(args.seeds),
        "iterations": ITERATIONS,
        "burnin": BURNIN,
        "sample_interval": SAMPLE,
    }

    # Resume matching Step 3 runs.
    # Legacy/incompatible outputs are preserved by renaming.
    resume = False

    if output.exists() and any(output.iterdir()):

        if manifest_path.is_file():
            old_manifest = read_json(manifest_path)

            resume = all(
                old_manifest.get(key) == value
                for key, value in source_hashes.items()
            )

        if not resume:
            backup_directory(output)

    output.mkdir(parents=True, exist_ok=True)

    crosswalk_file = output / "Node_crosswalk.csv"

    if resume:
        if (
            not crosswalk_file.is_file()
            or sha256(crosswalk_file)
            != old_manifest.get("crosswalk_sha256")
        ):
            raise ValueError(
                "Existing Step 3 crosswalk is invalid"
            )

        manifest = old_manifest

    else:
        write_csv(
            crosswalk_file,
            crosswalk
        )

        manifest = dict(source_hashes)
        manifest.update({
            "stage": 3,
            "status": "incomplete",
            "crosswalk_sha256": sha256(crosswalk_file),
            "runs": [],
        })

    # Preserve the transformed values as an auditable intermediate file.
    transformed_file = output / "Styelidae_length_ln.txt"
    if not (resume and transformed_file.is_file()):
        write_bayestraits_traits(
            transformed_file, traits, missing_code="?"
        )

    # Step 3: unknown sizes are now coded as "?".
    traits_file = (
        output / "Styelidae_size_step3.txt"
    )

    if resume and traits_file.is_file():
        if (
            sha256(traits_file)
            != manifest.get("step3_traits_sha256")
        ):
            raise ValueError(
                "Step 3 trait file has changed"
            )

    else:
        write_bayestraits_traits(
            traits_file,
            traits,
            missing_code="?"
        )

    manifest["step3_traits_sha256"] = sha256(
        traits_file
    )

    write_json(manifest_path, manifest)

    completed = {
        record["run"]: record
        for record in manifest["runs"]
    }

    for run_number, seed in enumerate(
        args.seeds,
        start=1
    ):

        folder = output / (
            f"run_{run_number:02d}_seed_{seed}"
        )

        commands = make_step2_options(
            assignments,
            index,
            seed
        )

        command_hash = hashlib.sha256(
            commands.encode("utf-8")
        ).hexdigest()

        # Reuse a completed run only when its command file
        # and ancestral log can be verified.
        if run_number in completed:

            record = completed[run_number]
            log_path = (
                args.output / record["log"]
            )

            command_path = (
                folder / "commands.txt"
            )

            require_files(
                log_path,
                command_path
            )

            if sha256(command_path) != command_hash:
                raise ValueError(
                    f"Commands changed for run {run_number}"
                )

            find_log_header(log_path)

            print(
                f"Reusing completed run {run_number}",
                flush=True
            )
            continue

        # Preserve a previous incomplete run.
        if folder.exists():
            backup_directory(folder)

        folder.mkdir(
            parents=True,
            exist_ok=True
        )

        shutil.copy2(
            model_path,
            folder / MODEL_FILENAME
        )

        print(
            f"Running chain {run_number}/5 "
            f"(seed={seed})",
            flush=True
        )

        execute_bayestraits(
            args.bt,
            folder,
            args.tree,
            traits_file,
            commands
        )

        log_path = find_ancestral_log(folder)

        record = {
            "run": run_number,
            "seed": seed,
            "log": str(
                log_path.relative_to(args.output)
            ),
            "commands_sha256": command_hash,
        }

        manifest["runs"].append(record)

        # Save progress after each successfully completed run.
        write_json(
            manifest_path,
            manifest
        )

    if len(manifest["runs"]) != 5:
        raise RuntimeError(
            "Not all five Step 3 runs completed"
        )

    manifest["runs"] = sorted(
        manifest["runs"],
        key=lambda x: x["run"]
    )

    manifest["status"] = "complete"

    write_json(
        manifest_path,
        manifest
    )

    print(
        "Stage 3 completed successfully",
        flush=True
    )


# ============================================================
# Step 3 log reader
# ============================================================

def read_mcmc_log(path, tags):
    header = find_log_header(path)

    data = pd.read_csv(
        path,
        sep="\t",
        skiprows=header,
        low_memory=False,
    )

    data.columns = [
        str(x).strip()
        for x in data.columns
    ]

    columns = [
        f"Est {tag} - 1"
        for tag in tags
    ]

    required = ["Iteration"] + columns

    missing = set(required) - set(data.columns)

    if missing:
        raise ValueError(
            f"Missing columns in {path}: "
            f"{sorted(missing)}"
        )

    data = data[required].copy()

    for column in required:
        data[column] = pd.to_numeric(
            data[column],
            errors="raise"
        )

    data = data[
        (data["Iteration"] > BURNIN)
        & (data["Iteration"] <= ITERATIONS)
    ]

    if len(data) != EXPECTED_DRAWS:
        raise ValueError(
            f"Expected {EXPECTED_DRAWS} samples, "
            f"found {len(data)} in {path}"
        )

    expected_iterations = np.arange(
        BURNIN + SAMPLE,
        ITERATIONS + 1,
        SAMPLE
    )

    actual_iterations = data[
        "Iteration"
    ].to_numpy()

    if not np.array_equal(
        actual_iterations,
        expected_iterations
    ):
        raise ValueError(
            f"Unexpected sampling iterations in {path}"
        )

    matrix = data[columns].to_numpy(
        dtype=float
    )

    if not np.isfinite(matrix).all():
        raise ValueError(
            f"Nonfinite posterior values in {path}"
        )

    return matrix


# ============================================================
# Stage 4
# ============================================================

def stage4(args):
    print(
        "Stage 4: ancestral-size summaries and diagnostics",
        flush=True
    )

    step2_dir = stage_path(args, 3)

    manifest_file = (
        step2_dir / "stage3_manifest.json"
    )
    crosswalk_file = (
        step2_dir / "Node_crosswalk.csv"
    )

    require_files(
        manifest_file,
        crosswalk_file
    )

    manifest = read_json(manifest_file)
    check_hashes(manifest, args)

    if manifest.get("status") != "complete":
        raise ValueError(
            "Step 3 is not marked complete"
        )

    if (
        sha256(crosswalk_file)
        != manifest["crosswalk_sha256"]
    ):
        raise ValueError(
            "Node crosswalk was modified"
        )

    crosswalk = pd.read_csv(
        crosswalk_file,
        dtype={"Node_ID": str}
    )

    tags = crosswalk[
        "BayesTraits_tag"
    ].tolist()

    runs = sorted(
        manifest["runs"],
        key=lambda x: x["run"]
    )

    if len(runs) != 5:
        raise ValueError(
            "Exactly five chains are required"
        )

    chains = []

    for record in runs:

        log_file = (
            args.output / record["log"]
        )

        require_files(log_file)

        print(
            f"Reading run {record['run']}",
            flush=True
        )

        matrix = read_mcmc_log(
            log_file,
            tags
        )

        chains.append(matrix)

    # Shape: 5 chains x 75000 samples x internal nodes.
    ln_samples = np.stack(
        chains,
        axis=0
    )

    output = stage_path(args, 4)
    new_stage_directory(output)

    np.savez_compressed(
        output / "posterior_ln.npz",
        ln_samples=ln_samples,
        tags=np.asarray(tags),
        seeds=np.asarray(
            [record["seed"] for record in runs]
        ),
    )

    summary_rows = []
    run_rows = []
    diagnostics = []

    for j, record in crosswalk.iterrows():

        node_id = record["Node_ID"]
        tag = record["BayesTraits_tag"]

        ln_chains = ln_samples[:, :, j]

        # Back-transform each posterior draw to millimetres.
        mm_chains = np.exp(ln_chains)

        if not np.isfinite(mm_chains).all():
            raise ValueError(
                f"Nonfinite size estimates for {node_id}"
            )

        pooled = summarize(mm_chains)

        run_eaps = np.mean(
            mm_chains,
            axis=1
        )

        # Diagnostics are calculated on the log scale.
        idata = az.from_dict(
            posterior={"ln_size": ln_chains}
        )

        rhat = float(
            az.rhat(
                idata,
                method="rank"
            )["ln_size"].values.item()
        )

        bulk_ess = float(
            az.ess(
                idata,
                method="bulk"
            )["ln_size"].values.item()
        )

        tail_ess = float(
            az.ess(
                idata,
                method="tail"
            )["ln_size"].values.item()
        )

        passed = bool(
            rhat < 1.01
            and bulk_ess >= 500
            and tail_ess >= 500
        )

        row = {
            "Node_ID": node_id,
            "BayesTraits_tag": tag,
            "Root_distance": record["Root_distance"],
            "Mean_EAP_5runs_mm": float(
                np.mean(run_eaps)
            ),
            "SD_EAP_5runs_mm": float(
                np.std(run_eaps, ddof=1)
            ),
            "Pooled_median_mm": pooled["Median"],
            "Pooled_Q1_mm": pooled["Q1"],
            "Pooled_Q3_mm": pooled["Q3"],
            "CrI_lower95_mm": pooled["Lower95"],
            "CrI_upper95_mm": pooled["Upper95"],
            "Rhat": rhat,
            "Bulk_ESS": bulk_ess,
            "Tail_ESS": tail_ess,
            "Diagnostic_OK": passed,
        }

        summary_rows.append(row)

        diagnostics.append({
            "Node_ID": node_id,
            "BayesTraits_tag": tag,
            "Rhat": rhat,
            "Bulk_ESS": bulk_ess,
            "Tail_ESS": tail_ess,
            "Diagnostic_OK": passed,
        })

        for run_i in range(5):

            stats = summarize(
                mm_chains[run_i]
            )

            run_rows.append({
                "Node_ID": node_id,
                "BayesTraits_tag": tag,
                "Run": run_i + 1,
                "Seed": runs[run_i]["seed"],
                "EAP_mm": stats["Mean"],
                "Median_mm": stats["Median"],
                "CrI_lower95_mm": stats["Lower95"],
                "CrI_upper95_mm": stats["Upper95"],
            })

    write_csv(
        output / "ancestral_summary.csv",
        summary_rows
    )

    write_csv(
        output / "ancestral_by_run.csv",
        run_rows
    )

    write_csv(
        output / "MCMC_diagnostics.csv",
        diagnostics
    )

    write_json(
        output / "stage4_manifest.json",
        {
            "stage": 4,
            "tree_sha256": sha256(args.tree),
            "source_traits_sha256": sha256(args.traits),
            "crosswalk_sha256": sha256(crosswalk_file),
            "chains": 5,
            "samples_per_chain": EXPECTED_DRAWS,
            "nodes_total": len(summary_rows),
            "nodes_pass": sum(
                row["Diagnostic_OK"]
                for row in diagnostics
            ),
            "nodes_fail": sum(
                not row["Diagnostic_OK"]
                for row in diagnostics
            ),
        }
    )

    passed_count = sum(
        row["Diagnostic_OK"]
        for row in diagnostics
    )

    print(
        f"Stage 4 completed: "
        f"{passed_count}/{len(diagnostics)} "
        "nodes passed MCMC diagnostics",
        flush=True
    )


# ============================================================
# target clade identification
# ============================================================

def get_target_clade(args, tree, index):

    if args.target_clade_taxa_file is None:
        taxa = DEFAULT_TARGET_CLADE_TAXA

    else:
        require_files(args.target_clade_taxa_file)

        taxa = [
            line.strip()
            for line in args.target_clade_taxa_file.read_text(
                encoding="utf-8"
            ).splitlines()
            if line.strip()
            and not line.lstrip().startswith("#")
        ]

    if len(taxa) != 10 or len(set(taxa)) != 10:
        raise ValueError(
            "target clade must contain exactly 10 taxa "
            "for the present Figure 3 analysis"
        )

    unknown = set(taxa) - set(index["tips"])

    if unknown:
        raise ValueError(
            f"target clade taxa not found: {sorted(unknown)}"
        )

    clade = tree.common_ancestor(
        *[
            index["tips"][name]
            for name in taxa
        ]
    )

    actual = set(
        index["descendants"][clade]
    )

    if actual != set(taxa):
        raise ValueError(
            "Selected target clade taxa are not monophyletic"
        )

    if clade not in index["parents"]:
        raise ValueError(
            "target clade LCA has no preceding ancestor"
        )

    return clade


def get_target_clade_edges(clade, index):
    """
    Nine internal branches (including the incoming stem)
    and ten terminal branches.
    """

    parent = index["parents"][clade]

    edges = [(parent, clade)]

    for node in clade.find_clades(order="preorder"):
        for child in node.clades:
            edges.append((node, child))

    internal_edges = [
        (p, c)
        for p, c in edges
        if not c.is_terminal()
    ]

    terminal_edges = [
        (p, c)
        for p, c in edges
        if c.is_terminal()
    ]

    internal_edges.sort(
        key=lambda pair: (
            index["distances"][pair[1]],
            index["descendants"][pair[1]],
        )
    )

    terminal_edges.sort(
        key=lambda pair: (
            index["distances"][pair[1]],
            pair[1].name,
        )
    )

    if (
        len(internal_edges) != 9
        or len(terminal_edges) != 10
    ):
        raise ValueError(
            "Expected nine internal and ten terminal "
            "target clade branches"
        )

    numbered = []

    for i, pair in enumerate(internal_edges, 1):
        numbered.append(
            (f"I{i:02d}", pair[0], pair[1])
        )

    for i, pair in enumerate(terminal_edges, 1):
        numbered.append(
            (f"T{i:02d}", pair[0], pair[1])
        )

    return numbered


# ============================================================
# Stage 6
# ============================================================

def branch_change_diagnostics(chains):
    """Diagnose the actual relative-change posterior, preserving chain order."""
    chains = np.asarray(chains, dtype=float)
    if chains.ndim != 2 or chains.shape[0] != 5 or chains.shape[1] < 4:
        raise ValueError("Expected five chains of relative-change draws")
    if not np.isfinite(chains).all():
        raise ValueError("Nonfinite relative-change draws")
    rhat = float(az.rhat(chains, method="rank"))
    bulk_ess = float(az.ess(chains, method="bulk"))
    tail_ess = float(az.ess(chains, method="tail", prob=(0.05, 0.95)))
    passed = bool(np.isfinite([rhat, bulk_ess, tail_ess]).all()
                  and rhat < 1.01 and bulk_ess >= 500 and tail_ess >= 500)
    p_by_run = np.mean(chains < 0, axis=1)
    return {
        "Rhat": rhat,
        "Bulk_ESS": bulk_ess,
        "Tail_ESS": tail_ess,
        "Diagnostic_OK": passed,
        "P_decrease_min_5runs": float(np.min(p_by_run)),
        "P_decrease_max_5runs": float(np.max(p_by_run)),
        "P_decrease_SD_5runs": float(np.std(p_by_run, ddof=1)),
    }


def stage6_branches(args):

    step2_dir = stage_path(args, 3)
    step3_dir = stage_path(args, 4)

    crosswalk_file = (
        step2_dir / "Node_crosswalk.csv"
    )

    posterior_file = (
        step3_dir / "posterior_ln.npz"
    )

    stage3_manifest = (
        step3_dir / "stage4_manifest.json"
    )

    require_files(
        crosswalk_file,
        posterior_file,
        stage3_manifest
    )

    previous = read_json(stage3_manifest)
    check_hashes(previous, args)

    tree = read_tree(args.tree)
    index = index_tree(tree)
    traits = read_traits(args.traits, tree)

    crosswalk = pd.read_csv(
        crosswalk_file
    )

    tag_by_id = dict(zip(
        crosswalk["Node_ID"],
        crosswalk["BayesTraits_tag"]
    ))

    with np.load(
        posterior_file,
        allow_pickle=False
    ) as archive:

        ln_samples = archive["ln_samples"]
        tags = archive["tags"].tolist()

    if ln_samples.shape != (5, EXPECTED_DRAWS, len(tags)):
        raise ValueError(f"Unexpected Step 4 posterior shape: {ln_samples.shape}")
    if len(set(tags)) != len(tags) or set(tags) != set(tag_by_id.values()):
        raise ValueError("Step 4 posterior tags do not match node crosswalk")
    if sha256(crosswalk_file) != previous["crosswalk_sha256"]:
        raise ValueError("Node crosswalk differs from Step 4")

    tag_columns = {
        tag: j
        for j, tag in enumerate(tags)
    }

    def get_ln_size(node):

        if node.is_terminal():

            value = traits[node.name]

            if value is None:
                raise ValueError(
                    "Missing observed size in target clade: "
                    f"{node.name}"
                )

            return np.full(
                ln_samples.shape[:2],
                value,
                dtype=float
            )

        identifier = index["node_ids"][node]
        tag = tag_by_id[identifier]

        return ln_samples[
            :, :, tag_columns[tag]
        ]

    clade = get_target_clade(
        args, tree, index
    )

    clade_id = index["node_ids"][clade]
    print(f"Stage 6: evolutionary changes associated with the {clade_id} clade", flush=True)
    preceding = index["parents"][clade]

    edges = get_target_clade_edges(
        clade,
        index
    )

    output = stage_path(args, 6)
    new_stage_directory(output)

    pooled_rows = []
    by_run_rows = []
    diagnostic_rows = []
    mean_factors = {}

    for edge_id, parent, child in edges:

        parent_ln = get_ln_size(parent)
        child_ln = get_ln_size(child)

        # Match parent and child posterior samples
        # by chain and iteration.
        relative_change = (
            100.0 *
            (np.exp(child_ln - parent_ln) - 1.0)
        )

        absolute_change = (
            np.exp(child_ln) - np.exp(parent_ln)
        )

        relative_stats = summarize(
            relative_change
        )

        absolute_stats = summarize(
            absolute_change
        )

        parent_id = node_name(
            parent,
            index
        )

        child_id = node_name(
            child,
            index
        )

        diagnostic = branch_change_diagnostics(relative_change)
        diagnostic_rows.append({
            "Edge_ID": edge_id,
            "Parent_ID": parent_id,
            "Child_ID": child_id,
            **diagnostic,
        })
        print(f"  {edge_id} {parent_id} -> {child_id}: "
              f"Rhat={diagnostic['Rhat']:.5f}, "
              f"bulk ESS={diagnostic['Bulk_ESS']:.1f}, "
              f"tail ESS={diagnostic['Tail_ESS']:.1f}, "
              f"pass={diagnostic['Diagnostic_OK']}", flush=True)

        pooled_rows.append({
            "Edge_ID": edge_id,
            "Parent_ID": parent_id,
            "Child_ID": child_id,
            "Parent_tag": (
                tag_by_id[parent_id]
                if not parent.is_terminal()
                else ""
            ),
            "Child_tag": (
                tag_by_id[child_id]
                if not child.is_terminal()
                else ""
            ),
            "Mean_change_pct": relative_stats["Mean"],
            "Median_change_pct": relative_stats["Median"],
            "CrI_lower95_pct": relative_stats["Lower95"],
            "CrI_upper95_pct": relative_stats["Upper95"],
            "P_decrease": float(
                np.mean(relative_change < 0)
            ),
            "P_increase": float(
                np.mean(relative_change > 0)
            ),
            "Mean_change_mm": absolute_stats["Mean"],
            "CrI_lower95_mm": absolute_stats["Lower95"],
            "CrI_upper95_mm": absolute_stats["Upper95"],
            **diagnostic,
        })

        mean_factors[(parent, child)] = (
            1.0 + relative_stats["Mean"] / 100.0
        )

        for run_i in range(5):

            r = summarize(
                relative_change[run_i]
            )

            a = summarize(
                absolute_change[run_i]
            )

            by_run_rows.append({
                "Edge_ID": edge_id,
                "Parent_ID": parent_id,
                "Child_ID": child_id,
                "Run": run_i + 1,
                "Mean_change_pct": r["Mean"],
                "Median_change_pct": r["Median"],
                "CrI_lower95_pct": r["Lower95"],
                "CrI_upper95_pct": r["Upper95"],
                "P_decrease": float(
                    np.mean(relative_change[run_i] < 0)
                ),
                "Mean_change_mm": a["Mean"],
            })

    write_csv(
        output / "branch_changes.csv",
        pooled_rows
    )

    write_csv(
        output / "branch_changes_by_run.csv",
        by_run_rows
    )

    write_csv(output / "branch_MCMC_diagnostics.csv", diagnostic_rows)

    # Relative circle diameters.
    # target clade LCA is normalized to 100.
    diameters = {clade: 100.0}

    incoming = mean_factors[
        (preceding, clade)
    ]

    if incoming <= 0:
        raise ValueError(
            "Nonpositive incoming change factor"
        )

    diameters[preceding] = (
        100.0 / incoming
    )

    for node in clade.find_clades(order="preorder"):

        for child in node.clades:

            diameters[child] = (
                diameters[node]
                * mean_factors[(node, child)]
            )

    diameter_rows = []

    for node, value in diameters.items():

        identifier = node_name(
            node,
            index
        )

        diameter_rows.append({
            "Node_or_tip_ID": identifier,
            "BayesTraits_tag": (
                tag_by_id[identifier]
                if not node.is_terminal()
                else ""
            ),
            "Relative_circle_diameter": value,
        })

    write_csv(
        output / "circle_diameters.csv",
        diameter_rows
    )

    # Ten reconstructed nodes:
    # preceding ancestor + nine target clade internal nodes.
    selected_nodes = [preceding] + [
        node
        for node in clade.find_clades()
        if not node.is_terminal()
    ]

    selected_nodes = sorted(
        set(selected_nodes),
        key=lambda node: (
            index["distances"][node],
            index["descendants"][node],
        )
    )

    clade_node_rows = []

    for node in selected_nodes:

        identifier = index["node_ids"][node]

        clade_node_rows.append({
            "Node_ID": identifier,
            "BayesTraits_tag": tag_by_id[identifier],
            "Root_distance": index["distances"][node],
        })

    write_csv(
        output / f"{clade_id}_clade_nodes.csv",
        clade_node_rows
    )

    # Export the reference value for compatibility with earlier figure data.
    # Use the same natural-log input representation as the branch analysis.
    extant = [math.exp(traits[tip.name]) for tip in clade.get_terminals()]
    references = [{
        "Reference": f"{clade_id}_clade_mean",
        "Length_mm": float(np.mean(extant)),
    }]

    write_csv(
        output / "Figure3A_references.csv",
        references
    )

    write_json(
        output / "stage6_manifest.json",
        {
            "stage": 6,
            "tree_sha256": sha256(args.tree),
            "source_traits_sha256": sha256(args.traits),
            "target_clade_LCA_ID": index["node_ids"][clade],
            "preceding_ancestor_ID": (
                index["node_ids"][preceding]
            ),
            "internal_edges": 9,
            "terminal_edges": 10,
            "chains": 5,
            "samples_per_chain": EXPECTED_DRAWS,
            "diagnostic_variable": "relative_change_pct",
            "diagnostic_criteria": {"Rhat_lt": 1.01, "Bulk_ESS_ge": 500, "Tail_ESS_ge": 500},
            "edges_pass": sum(row["Diagnostic_OK"] for row in diagnostic_rows),
            "edges_fail": sum(not row["Diagnostic_OK"] for row in diagnostic_rows),
            "arviz_version": az.__version__,
            "branch_diagnostics_sha256": sha256(output / "branch_MCMC_diagnostics.csv"),
        }
    )

    print(
        f"Stage 6 completed: {len(diagnostic_rows)} branches; "
        f"{sum(row['Diagnostic_OK'] for row in diagnostic_rows)}/{len(diagnostic_rows)} "
        "passed MCMC diagnostics",
        flush=True
    )


# ============================================================
# Stage 6
# ============================================================

def stage5_threshold(args):
    """Methods Step 5: compare ancestral lengths with the extant clade mean."""
    s2, s3 = stage_path(args, 3), stage_path(args, 4)
    m2 = read_json(s2 / "stage3_manifest.json")
    m3 = read_json(s3 / "stage4_manifest.json")
    for manifest in (m2, m3):
        check_hashes(manifest, args)
    cross = s2 / "Node_crosswalk.csv"
    if m2.get("status") != "complete" or sha256(cross) != m2["crosswalk_sha256"] or sha256(cross) != m3["crosswalk_sha256"]:
        raise ValueError("Invalid ancestral posterior inputs")
    tree = read_tree(args.tree)
    index = index_tree(tree)
    traits = read_traits(args.traits, tree)
    clade = get_target_clade(args, tree, index)
    clade_id = index["node_ids"][clade]
    parent_id = index["node_ids"][index["parents"][clade]]
    ancestral = pd.read_csv(s3 / "ancestral_summary.csv")
    crosswalk = pd.read_csv(cross)
    if any(traits[tip.name] is None for tip in clade.get_terminals()):
        raise ValueError("Missing observed length in target clade")
    output = args.output / "step5"
    new_stage_directory(output)
    step3_dir = s3
    fig3a = (
        ancestral
        .set_index("Node_ID")
        .loc[[parent_id, clade_id]]
        .reset_index()
    )

    fig3a.to_csv(
        output / "Figure3A_2nodes.csv",
        index=False
    )

    extant = [math.exp(traits[tip.name]) for tip in clade.get_terminals()]
    references = pd.DataFrame([{"Reference": f"{clade_id}_clade_mean", "Length_mm": float(np.mean(extant))}])
    references.to_csv(
        output / "Figure3A_references.csv",
        index=False
    )

    tag_by_id = dict(zip(
        crosswalk["Node_ID"],
        crosswalk["BayesTraits_tag"]
    ))

    with np.load(
        step3_dir / "posterior_ln.npz",
        allow_pickle=False
    ) as archive:

        ln_samples = archive["ln_samples"]
        tags = archive["tags"].tolist()
        seeds = archive["seeds"].tolist()

    if (ln_samples.shape != (5, EXPECTED_DRAWS, len(tags)) or
        len(set(tags)) != len(tags) or set(tags) != set(tag_by_id.values()) or
        seeds != m2["seeds"]):
        raise ValueError("Step 4 posterior shape, tags or seeds do not match Step 3")

    parent_column = tags.index(
        tag_by_id[parent_id]
    )

    clade_column = tags.index(
        tag_by_id[clade_id]
    )

    posterior_output = (
        output / "Figure3A_posterior_samples.csv"
    )

    for run_i in range(5):

        chunk = pd.DataFrame({
            "Run": run_i + 1,
            "Seed": seeds[run_i],
            "Iteration": np.arange(
                BURNIN + SAMPLE,
                ITERATIONS + 1,
                SAMPLE
            ),
            f"{parent_id}_mm": np.exp(
                ln_samples[
                    run_i, :, parent_column
                ]
            ),
            f"{clade_id}_mm": np.exp(
                ln_samples[
                    run_i, :, clade_column
                ]
            ),
        })

        chunk.to_csv(
            posterior_output,
            mode="w" if run_i == 0 else "a",
            header=(run_i == 0),
            index=False
        )

    # Posterior probabilities of exceeding
    # the arithmetic mean of observed extant focal-clade lengths.
    threshold_rows = []

    for node_id, column in [
        (parent_id, parent_column),
        (clade_id, clade_column),
    ]:

        sizes = np.exp(
            ln_samples[:, :, column]
        )

        for _, ref in references.iterrows():

            threshold_rows.append({
                "Node_ID": node_id,
                "BayesTraits_tag": tag_by_id[node_id],
                "Reference": ref["Reference"],
                "Reference_mm": ref["Length_mm"],
                "P_size_greater": float(
                    np.mean(
                        sizes > ref["Length_mm"]
                    )
                ),
            })

    write_csv(
        output / "Figure3A_thresholds.csv",
        threshold_rows
    )

    # --------------------------------------------------------
    write_json(output / "stage5_manifest.json", {"stage": 5, "status": "complete",
        "tree_sha256": sha256(args.tree), "source_traits_sha256": sha256(args.traits),
        "crosswalk_sha256": sha256(cross), "posterior_sha256": sha256(s3 / "posterior_ln.npz"),
        "target_clade_LCA_ID": clade_id, "preceding_ancestor_ID": parent_id})


def stage6_export(args):
    print(
        "Stage 6: exporting Figure and Supplementary data",
        flush=True
    )

    step2_dir = stage_path(args, 3)
    step3_dir = stage_path(args, 4)
    step4_dir = stage_path(args, 6)

    required = [
        step2_dir / "Node_crosswalk.csv",
        step3_dir / "ancestral_summary.csv",
        step3_dir / "ancestral_by_run.csv",
        step3_dir / "MCMC_diagnostics.csv",
        step3_dir / "posterior_ln.npz",
        step4_dir / "branch_changes.csv",
        step4_dir / "branch_changes_by_run.csv",
        step4_dir / "branch_MCMC_diagnostics.csv",
        step4_dir / "circle_diameters.csv",
        step4_dir / "Figure3A_references.csv",
        step4_dir / "stage6_manifest.json",
    ]

    require_files(*required)

    stage4_info = read_json(
        step4_dir / "stage6_manifest.json"
    )

    check_hashes(stage4_info, args)
    if sha256(step4_dir / "branch_MCMC_diagnostics.csv") != stage4_info.get("branch_diagnostics_sha256"):
        raise ValueError("Step 6 branch diagnostics missing or changed; rerun Step 6")
    clade_id = stage4_info["target_clade_LCA_ID"]
    require_files(step4_dir / f"{clade_id}_clade_nodes.csv")

    output = stage_path(args, 6)
    if (output / "export_manifest.json").exists():
        raise FileExistsError("Step 6 figure export already exists")

    ancestral = pd.read_csv(
        step3_dir / "ancestral_summary.csv"
    )

    by_run = pd.read_csv(
        step3_dir / "ancestral_by_run.csv"
    )

    clade_nodes = pd.read_csv(
        step4_dir / f"{clade_id}_clade_nodes.csv"
    )

    crosswalk = pd.read_csv(
        step2_dir / "Node_crosswalk.csv"
    )

    # --------------------------------------------------------
    # Figure 2A
    # --------------------------------------------------------

    ancestral.to_csv(
        output / "Figure2A_ancestral_sizes.csv",
        index=False
    )

    tree = read_tree(args.tree)
    traits = read_traits(args.traits, tree)

    tip_rows = []

    for taxon, ln_value in traits.items():

        tip_rows.append({
            "Taxon": taxon,
            "Observed_length_mm": (
                math.exp(ln_value)
                if ln_value is not None
                else np.nan
            ),
            "Length_status": (
                "observed"
                if ln_value is not None
                else "missing"
            ),
        })

    write_csv(
        output / "Figure2A_tip_lengths.csv",
        tip_rows
    )

    # --------------------------------------------------------
    # Figure 2B
    # --------------------------------------------------------

    clade_ids = clade_nodes[
        "Node_ID"
    ].tolist()

    fig2b = (
        ancestral
        .set_index("Node_ID")
        .loc[clade_ids]
        .reset_index()
    )

    fig2b.to_csv(
        output / "Figure2B_10nodes.csv",
        index=False
    )

    # Methods Step 5 threshold products are also included in the figure export.
    parent_id = stage4_info["preceding_ancestor_ID"]
    threshold_dir = args.output / "step5"
    threshold_manifest = read_json(threshold_dir / "stage5_manifest.json")
    check_hashes(threshold_manifest, args)
    if (threshold_manifest["target_clade_LCA_ID"] != clade_id or
        threshold_manifest["preceding_ancestor_ID"] != parent_id or
        threshold_manifest["crosswalk_sha256"] != sha256(step2_dir / "Node_crosswalk.csv") or
        threshold_manifest["posterior_sha256"] != sha256(step3_dir / "posterior_ln.npz")):
        raise ValueError("Methods Step 5 threshold inputs differ from current inputs")
    for name in ("Figure3A_2nodes.csv", "Figure3A_references.csv", "Figure3A_posterior_samples.csv", "Figure3A_thresholds.csv"):
        shutil.copy2(threshold_dir / name, output / name)

    # --------------------------------------------------------
    # Figure 3B
    # --------------------------------------------------------

    files_to_copy = {
        "branch_changes.csv":
            "Figure3B_19edges.csv",
        "branch_changes_by_run.csv":
            "Figure3B_19edges_by_run.csv",
        "circle_diameters.csv":
            "Figure3B_circle_diameters.csv",
        "branch_MCMC_diagnostics.csv":
            "Supplementary_branch_MCMC_diagnostics.csv",
    }

    for source, destination in files_to_copy.items():

        shutil.copy2(
            step4_dir / source,
            output / destination
        )

    # --------------------------------------------------------
    # Supplementary
    # --------------------------------------------------------

    by_run.to_csv(
        output / "Supplementary_ancestral_by_run.csv",
        index=False
    )

    shutil.copy2(
        step3_dir / "MCMC_diagnostics.csv",
        output / "Supplementary_MCMC_diagnostics.csv"
    )

    shutil.copy2(
        step2_dir / "Node_crosswalk.csv",
        output / "Node_crosswalk.csv"
    )

    write_json(
        output / "export_manifest.json",
        {
            "stage": 6,
            "tree_sha256": sha256(args.tree),
            "source_traits_sha256": sha256(args.traits),
            "node_count": len(ancestral),
            "branch_diagnostics_sha256": stage4_info["branch_diagnostics_sha256"],
            "edges_pass": stage4_info["edges_pass"],
            "edges_fail": stage4_info["edges_fail"],
            "target_clade_LCA_ID": clade_id,
            "preceding_ancestor_ID": parent_id,
            "python_version": sys.version,
            "numpy_version": np.__version__,
            "pandas_version": pd.__version__,
            "arviz_version": az.__version__,
        }
    )

    print(
        f"Stage 6 completed: {output}",
        flush=True
    )


# ============================================================
# Steps 7–9: ML sensitivity and descriptive consistency
# ============================================================

def sensitivity_inputs(args):
    """Verify the existing MCMC/export inputs and resolve the focal clade."""
    s2, s3, s5 = (stage_path(args, i) for i in (3, 4, 6))
    m2 = read_json(s2 / "stage3_manifest.json")
    m3 = read_json(s3 / "stage4_manifest.json")
    m5 = read_json(s5 / "export_manifest.json")
    for manifest in (m2, m3, m5):
        check_hashes(manifest, args)
    if m2.get("status") != "complete":
        raise ValueError("Step 3 is not complete")
    cross = s2 / "Node_crosswalk.csv"
    if sha256(cross) != m2["crosswalk_sha256"] or sha256(cross) != m3["crosswalk_sha256"] or sha256(cross) != sha256(s5 / "Node_crosswalk.csv"):
        raise ValueError("Node crosswalk mismatch among Steps 3, 4 and 6")
    tree = read_tree(args.tree)
    index = index_tree(tree)
    read_traits(args.traits, tree)
    clade = get_target_clade(args, tree, index)
    rows = pd.read_csv(cross, dtype=str, keep_default_na=False)
    if len(rows) != len(tree.get_nonterminals()) or rows.Node_ID.duplicated().any():
        raise ValueError("Invalid node crosswalk")
    desc = {frozenset(row.Descendant_taxa.split(";")): row.Node_ID for row in rows.itertuples()}
    expected = {frozenset(index["descendants"][n]) for n in tree.get_nonterminals()}
    if set(desc) != expected:
        raise ValueError("Crosswalk descendant sets differ from tree")
    focal = desc[frozenset(index["descendants"][clade])]
    parent = desc[frozenset(index["descendants"][index["parents"][clade]])]
    if (focal, parent) != (m5["target_clade_LCA_ID"], m5["preceding_ancestor_ID"]):
        raise ValueError("Target clade differs from Step 6")
    return m2, rows, focal, parent


def run_r(args, script_name, options):
    script = Path(__file__).resolve().parent / script_name
    require_files(script)
    executable = str(args.rscript)
    # WSL interoperability: Windows R cannot inherit a UNC working directory.
    # Convert all filesystem arguments, including the comma-separated log list.
    if sys.platform.startswith("linux") and executable.lower().endswith(".exe"):
        def windows_path(value):
            result = subprocess.check_output(
                ["wslpath", "-w", str(Path(value).resolve())], text=True
            ).strip()
            return result.replace("\\", "/")

        converted = []
        path_flags = {"--tree", "--data", "--tags", "--clade-file", "--out", "--bm", "--summary", "--groups"}
        if len(options) % 2:
            raise ValueError("Expected paired R command options")
        for flag, value in zip(options[::2], options[1::2]):
            if flag in path_flags:
                value = windows_path(value)
            elif flag == "--logs":
                value = ",".join(windows_path(p) for p in str(value).split(","))
            converted.extend([str(flag), str(value)])
        subprocess.run([executable, windows_path(script), *converted],
                       cwd="/mnt/c", check=True)
    else:
        subprocess.run([executable, str(script), *map(str, options)], check=True)


def stage7(args):
    import tempfile
    m2, rows, focal, parent = sensitivity_inputs(args)
    output = stage_path(args, 7)
    new_stage_directory(output)
    # R accepts a CSV; copy the raw numeric tokens without back-transforming them.
    # Tags use Node_ID rather than a possibly different BayesTraits tag.
    with tempfile.TemporaryDirectory(prefix="length_sensitivity_") as temp:
        tmp = Path(temp)
        traits = tmp / "raw_traits.csv"
        tags = tmp / "node_tags.txt"
        raw = [line.split() for line in args.traits.read_text(encoding="utf-8").splitlines()
               if line.strip() and not line.lstrip().startswith("#")]
        pd.DataFrame(raw, columns=["Taxon", "Length_mm"]).to_csv(traits, index=False)
        lines = []
        for row in rows.itertuples():
            pair = row.Selected_taxa.split(";")
            if len(pair) != 2:
                raise ValueError(f"Invalid selected taxa for {row.Node_ID}")
            lines.extend([f"AddTag {row.Node_ID} {pair[0]} {pair[1]}",
                          f"AddMRCA {row.Node_ID} {row.Node_ID}"])
        tags.write_text("\n".join(lines) + "\n", encoding="utf-8")
        print(f"Stage 7: model sensitivity for the {focal} clade", flush=True)
        run_r(args, "model_sensitivity.R", ["--tree", args.tree, "--data", traits,
              "--tags", tags, "--clade-node", focal, "--value-col", "Length_mm",
              "--input-scale", "raw", "--analysis-scale", "ln", "--tree-format", "nexus",
              "--stem-regime", args.stem_regime, "--include-stem", "true", "--out", output])
        # Preserve the exact generated inputs, which otherwise live in a temporary directory.
        shutil.copy2(traits, output / "raw_traits.csv")
        shutil.copy2(tags, output / "node_tags.txt")
        manifest_path = output / "Input_manifest.csv"
        r_manifest = pd.read_csv(manifest_path)
        r_manifest.loc[r_manifest.Role == "data", "File"] = "raw_traits.csv"
        r_manifest.loc[r_manifest.Role == "tags", "File"] = "node_tags.txt"
        r_manifest.to_csv(manifest_path, index=False)
    mapped = pd.read_csv(output / "Node_mapping.csv", dtype=str)
    def lookup(frame):
        return {r.Node_ID: frozenset(r.Descendant_taxa.split(";")) for r in frame.itertuples()}
    if len(mapped) != len(rows) or mapped.Node_ID.duplicated().any() or lookup(mapped) != lookup(rows):
        raise ValueError("R and BayesTraits node mappings differ")
    models = pd.read_csv(output / "Ancestral_nodes_all_models.csv")
    edges = pd.read_csv(output / "Focal_clade_edges_all_models.csv")
    names = {"BM1", "BMS", "OU1_rootFALSE", "OU1_rootTRUE"}
    expected_edges = pd.read_csv(stage_path(args, 6) / "Figure3B_19edges.csv")
    keys = set(zip(expected_edges.Parent_ID, expected_edges.Child_ID))
    if set(models.Model) != names or set(edges.Model) != names:
        raise ValueError("Missing fitted model")
    for model in names:
        a = models[models.Model == model]
        e = edges[edges.Model == model]
        if len(a) != len(rows) or set(a.Node_ID) != set(rows.Node_ID):
            raise ValueError(f"Missing or duplicate nodes: {model}")
        if len(e) != len(keys) or set(zip(e.Parent_ID_or_taxon, e.Child_ID_or_taxon)) != keys:
            raise ValueError(f"Focal edge mismatch: {model}")
    write_json(output / "stage7_manifest.json", {"stage": 7, "status": "complete",
        "tree_sha256": sha256(args.tree), "source_traits_sha256": sha256(args.traits),
        "crosswalk_sha256": m2["crosswalk_sha256"], "focal_node": focal, "parent_node": parent,
        "stem_regime": args.stem_regime, "ancestral_models_sha256": sha256(output / "Ancestral_nodes_all_models.csv"),
        "edges_sha256": sha256(output / "Focal_clade_edges_all_models.csv"),
        "script_sha256": sha256(Path(__file__).resolve().parent / "model_sensitivity.R")})


def stage8(args):
    m2, rows, focal, parent = sensitivity_inputs(args)
    s6, s5 = stage_path(args, 7), stage_path(args, 6)
    m6 = read_json(s6 / "stage7_manifest.json")
    check_hashes(m6, args)
    if (m6.get("status") != "complete" or m6["crosswalk_sha256"] != m2["crosswalk_sha256"] or
        m6["focal_node"] != focal or m6["parent_node"] != parent):
        raise ValueError("Step 7 manifest differs from current inputs")
    bm = s6 / "Ancestral_nodes_all_models.csv"
    edgefile = s6 / "Focal_clade_edges_all_models.csv"
    if sha256(bm) != m6["ancestral_models_sha256"] or sha256(edgefile) != m6["edges_sha256"]:
        raise ValueError("Step 7 output changed")
    runs = sorted(m2["runs"], key=lambda x: x["run"])
    if [r["run"] for r in runs] != list(range(1, 6)):
        raise ValueError("Expected five MCMC runs")
    logs = [args.output / r["log"] for r in runs]
    require_files(*logs)
    if any("," in str(f) for f in logs):
        raise ValueError("Log paths cannot contain commas")
    output = stage_path(args, 8)
    new_stage_directory(output)
    run_r(args, "check_bm_mcmc_vs_bm1.R", ["--bm", bm, "--summary", s5 / "Figure2B_10nodes.csv",
          "--logs", ",".join(map(str, logs)), "--burnin", BURNIN, "--trace-scale", "ln", "--out", output])
    write_json(output / "stage8_manifest.json", {"stage": 8, "status": "complete",
        "tree_sha256": sha256(args.tree), "source_traits_sha256": sha256(args.traits),
        "crosswalk_sha256": m2["crosswalk_sha256"], "focal_node": focal,
        "step7_manifest_sha256": sha256(s6 / "stage7_manifest.json"),
        "logs_sha256": [sha256(f) for f in logs],
        "script_sha256": sha256(Path(__file__).resolve().parent / "check_bm_mcmc_vs_bm1.R")})


def stage9_comparison(args):
    m2, rows, focal, parent = sensitivity_inputs(args)
    s6, s5 = stage_path(args, 7), stage_path(args, 6)
    m6 = read_json(s6 / "stage7_manifest.json")
    check_hashes(m6, args)
    if (m6.get("status") != "complete" or m6["crosswalk_sha256"] != m2["crosswalk_sha256"] or
        m6["focal_node"] != focal or m6["parent_node"] != parent):
        raise ValueError("Model sensitivity manifest differs from current inputs")
    bm = s6 / "Ancestral_nodes_all_models.csv"
    edgefile = s6 / "Focal_clade_edges_all_models.csv"
    if sha256(bm) != m6["ancestral_models_sha256"] or sha256(edgefile) != m6["edges_sha256"]:
        raise ValueError("Model sensitivity output changed")
    output = args.output / "step9"
    new_stage_directory(output)
    # Compare point-estimate branch directions with posterior mean directions descriptively.
    mcmc = pd.read_csv(s5 / "Figure3B_19edges.csv")
    ml = pd.read_csv(edgefile).rename(columns={"Parent_ID_or_taxon": "Parent_ID", "Child_ID_or_taxon": "Child_ID"})
    joined = ml.merge(mcmc[["Parent_ID", "Child_ID", "Mean_change_pct", "P_decrease"]],
                      on=["Parent_ID", "Child_ID"], how="left", validate="many_to_one")
    if joined.Mean_change_pct.isna().any():
        raise ValueError("Missing matched MCMC edge")
    joined["Direction_agrees"] = np.where(np.isfinite(joined.Relative_change_percent),
        np.sign(joined.Relative_change_percent) == np.sign(joined.Mean_change_pct), np.nan)
    joined["ML_direction"] = np.sign(joined.Relative_change_percent)
    joined["BI_mean_direction"] = np.sign(joined.Mean_change_pct)
    joined.to_csv(output / "Branch_direction_comparison.csv", index=False)
    ancestral = pd.read_csv(bm)
    bi = pd.read_csv(s5 / "Figure2A_ancestral_sizes.csv")
    ancestral.merge(bi[["Node_ID", "Mean_EAP_5runs_mm", "Diagnostic_OK"]], on="Node_ID", how="left", validate="many_to_one").to_csv(output / "Ancestral_length_comparison.csv", index=False)
    write_json(output / "stage9_manifest.json", {"stage": 9, "status": "complete",
        "tree_sha256": sha256(args.tree), "source_traits_sha256": sha256(args.traits),
        "crosswalk_sha256": m2["crosswalk_sha256"], "focal_node": focal,
        "model_manifest_sha256": sha256(s6 / "stage7_manifest.json")})


# ============================================================
# Command-line interface
# ============================================================

def prepare_pgls(args):
    """Resolve all study-specific groups from a declarative TSV and the full tree."""
    tree = read_tree(args.tree)
    idx = index_tree(tree)
    log_values = read_traits(args.traits, tree)
    raw_values = dict(line.split() for line in args.traits.read_text(encoding='utf-8').splitlines()
                      if line.strip() and not line.lstrip().startswith('#'))
    metadata = pd.read_csv(args.metadata, encoding='utf-8-sig', dtype=str, keep_default_na=False)
    required = {'Species', 'Family', 'Coloniality', 'Length (mm)'}
    if not required <= set(metadata.columns):
        raise ValueError(f'Missing metadata columns: {required - set(metadata.columns)}')
    metadata['Taxon'] = metadata.Species.map(lambda s: re.sub(r'\s+', '_', s.strip()).rstrip('.'))
    if metadata.Taxon.duplicated().any() or set(metadata.Taxon) != set(log_values):
        raise ValueError('Metadata taxa differ from tree, or are duplicated')
    metadata['Family'] = metadata.Family.str.strip().replace('', np.nan).ffill()
    if metadata.Family.isna().any():
        raise ValueError('Missing family information')
    metadata['Coloniality'] = metadata.Coloniality.str.strip().str.lower().map({'solitary': 0, 'colonial': 1})
    if metadata.Coloniality.isna().any():
        raise ValueError('Invalid coloniality coding')
    metadata['Coloniality'] = metadata.Coloniality.astype(int)
    rows = []
    for row in metadata.to_dict('records'):
        taxon = row['Taxon']
        token = row['Length (mm)'].strip()
        missing = token.upper() in {'', '-', '?', 'NA', 'NAN', '—', '–'}
        length = None if log_values[taxon] is None else float(raw_values[taxon])
        if missing != (length is None) or (not missing and not math.isclose(float(token), length, rel_tol=1e-12, abs_tol=1e-12)):
            raise ValueError(f'Length mismatch between metadata and trait input: {taxon}')
        rows.append({'Taxon': taxon, 'Family': row['Family'], 'Coloniality': row['Coloniality'],
                     'Length_mm': length, 'ln_length_mm': log_values[taxon]})
    all_data = pd.DataFrame(rows)
    data = all_data.dropna(subset=['Length_mm']).copy()
    observed = set(data.Taxon)
    colonial = set(data.loc[data.Coloniality == 1, 'Taxon'])
    config = pd.read_csv(args.pgls_groups, sep='\t', dtype=str, keep_default_na=False)
    columns = {'kind', 'name', 'selector', 'value', 'expected_n', 'expected_status'}
    if set(config.columns) != columns or config.empty or config[['kind','name']].duplicated().any():
        raise ValueError('Invalid PGLS group configuration')
    groups = {}
    membership = []
    definitions = []
    for row in config.itertuples(index=False):
        if row.kind not in {'exclude', 'describe'} or not row.name.strip():
            raise ValueError('Invalid group kind/name')
        value = row.value.strip()
        node_id = ''
        if row.selector == 'none':
            selected = set()
        elif row.selector in {'clade', 'colonial_outside_clade', 'taxa'}:
            taxa = set(value.split(';'))
            if not taxa <= set(log_values) or not taxa:
                raise ValueError(f'Unknown taxa in {row.name}: {taxa - set(log_values)}')
            if row.selector == 'taxa':
                selected = taxa & observed
            else:
                if len(taxa) < 2:
                    raise ValueError('Clade requires at least two anchors')
                node = tree.common_ancestor([idx['tips'][t] for t in sorted(taxa)])
                node_id = idx['node_ids'][node]
                selected = set(idx['descendants'][node]) & observed
                if row.selector == 'colonial_outside_clade':
                    selected = colonial - selected
        elif row.selector == 'status':
            if value not in {'0','1'}:
                raise ValueError('Status must be 0 or 1')
            selected = set(data.loc[data.Coloniality == int(value), 'Taxon'])
        elif row.selector in {'family_status', 'family_status_minus_group'}:
            parts = value.split(';')
            if len(parts) != (3 if row.selector.endswith('minus_group') else 2) or parts[1] not in {'0','1'}:
                raise ValueError(f'Invalid family/status selector: {row.name}')
            selected = set(data.loc[(data.Family == parts[0]) & (data.Coloniality == int(parts[1])), 'Taxon'])
            if len(parts) == 3:
                selected -= groups[('describe', parts[2])]
        else:
            raise ValueError(f'Unknown selector: {row.selector}')
        if row.expected_n and len(selected) != int(row.expected_n):
            raise ValueError(f'{row.name}: expected {row.expected_n}, found {len(selected)}')
        if row.expected_status:
            if row.expected_status not in {'0', '1'}:
                raise ValueError(f'Invalid expected status: {row.name}')
            allowed = colonial if row.expected_status == '1' else observed - colonial
            if not selected <= allowed:
                raise ValueError(f'Unexpected coloniality in {row.name}')
        if row.kind == 'describe' and not selected:
            raise ValueError(f'Empty descriptive group: {row.name}')
        groups[(row.kind, row.name)] = selected
        definitions.append({'Kind': row.kind, 'Name': row.name, 'Selector': row.selector,
                            'Value': value, 'Node_ID': node_id, 'N_selected': len(selected),
                            'Expected_status': row.expected_status})
        for taxon in sorted(observed):
            membership.append({'Kind': row.kind, 'Name': row.name, 'Taxon': taxon,
                               'Selected': int(taxon in selected)})
    baselines = [name for (kind,name), taxa in groups.items() if kind == 'exclude' and not taxa]
    if len(baselines) != 1:
        raise ValueError('Exactly one full-data baseline is required')
    for (kind,name), taxa in groups.items():
        if kind == 'exclude':
            retained = observed - taxa
            if min(len(retained & colonial), len(retained - colonial)) < 2:
                raise ValueError(f'Insufficient observations in {name}')
    return all_data, data, definitions, membership, baselines[0]


def stage1(args):
    require_files(args.metadata, args.pgls_groups, Path(__file__).resolve().parent / 'pgls_analysis.R')
    all_data, data, definitions, membership, baseline = prepare_pgls(args)
    output = stage_path(args, 1)
    new_stage_directory(output)
    all_data.to_csv(output / 'PGLS_all_OTUs.csv', index=False)
    data.to_csv(output / 'PGLS_input.csv', index=False)
    write_csv(output / 'PGLS_group_definitions.csv', definitions)
    write_csv(output / 'PGLS_group_membership.csv', membership)
    shutil.copy2(args.pgls_groups, output / 'pgls_groups.tsv')
    print(f'Step 1: {len(data)} observed OTUs of {len(all_data)}; '
          f'{sum(data.Coloniality == 0)} solitary, {sum(data.Coloniality == 1)} colonial', flush=True)
    run_r(args, 'pgls_analysis.R', ['--tree', args.tree, '--data', output / 'PGLS_input.csv',
          '--groups', output / 'PGLS_group_membership.csv', '--baseline', baseline, '--out', output])
    results = pd.read_csv(output / 'PGLS_results.csv')
    expected = {(r['Name'], model) for r in definitions if r['Kind'] == 'exclude' for model in ('BM','lambda')}
    if len(results) != len(expected) or set(zip(results.Scenario, results.Model)) != expected or results.Error.fillna('').ne('').any():
        raise ValueError('Incomplete PGLS model results')
    write_json(output / 'stage1_manifest.json', {'stage': 1, 'status': 'complete',
        'tree_sha256': sha256(args.tree), 'source_traits_sha256': sha256(args.traits),
        'metadata_sha256': sha256(args.metadata), 'groups_sha256': sha256(args.pgls_groups),
        'script_sha256': sha256(Path(__file__).resolve().parent / 'pgls_analysis.R'),
        'n_observed': len(data), 'n_models': len(results),
        'results_sha256': sha256(output / 'PGLS_results.csv')})


def select_stages(args, parser):

    if args.step is not None:

        if args.to_step is not None:
            parser.error(
                "--step cannot be combined with --to-step"
            )

        return [args.step]

    if args.steps is not None:

        if args.to_step is not None:
            parser.error(
                "--steps cannot be combined with --to-step"
            )

        try:
            result = [
                int(x.strip())
                for x in args.steps.split(",")
            ]
        except ValueError:
            parser.error(
                "--steps must contain comma-separated integers"
            )

        if (
            not result
            or any(x not in STAGE_NAMES for x in result)
            or len(set(result)) != len(result)
        ):
            parser.error(
                "Invalid --steps selection"
            )

        return sorted(result)

    first = (
        args.from_step
        if args.from_step is not None
        else 1
    )

    last = (
        args.to_step
        if args.to_step is not None
        else 9
    )

    if first > last:
        parser.error(
            "--from-step cannot exceed --to-step"
        )

    return list(range(first, last + 1))


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Reproducible ancestral body/zooid "
            "length analysis pipeline"
        )
    )

    parser.add_argument(
        "--bt",
        type=Path,
        default=None,
        help="Path to the BayesTraits executable"
    )

    parser.add_argument(
        "--tree",
        type=Path,
        default=Path(
            "tree.nexus"
        )
    )

    parser.add_argument(
        "--traits",
        type=Path,
        default=Path(
            "Styelidae_length.txt"
        )
    )

    parser.add_argument(
        "--tags-file",
        type=Path,
        default=None,
        help=(
            "Optional manual AddTag definitions. "
            "If omitted, node_tags.txt is used when "
            "present; otherwise tags are automatic."
        )
    )

    parser.add_argument(
        "--model-file",
        type=Path,
        default=None,
        help=(
            "Existing SizeModels.bin. "
            "Useful for starting from Step 3."
        )
    )

    parser.add_argument(
        "--target-clade-taxa-file",
        type=Path,
        default=None,
        help=(
            "Optional text file specifying "
            "the ten target clade taxa"
        )
    )

    parser.add_argument(
        "--output",
        type=Path,
        default=Path(
            "length_pipeline_output_methods"
        )
    )

    parser.add_argument(
        "--seeds",
        type=int,
        nargs=5,
        default=SEEDS,
        help="Five distinct random seeds"
    )

    group = parser.add_mutually_exclusive_group()

    group.add_argument(
        "--step",
        type=int,
        choices=range(1, 10),
        help="Run one step only"
    )

    group.add_argument(
        "--steps",
        type=str,
        help="Run selected steps, e.g. 2,4"
    )

    group.add_argument(
        "--from-step",
        type=int,
        choices=range(1, 10),
        help="First step to execute"
    )

    parser.add_argument(
        "--to-step",
        type=int,
        choices=range(1, 10),
        help="Last step to execute"
    )

    parser.add_argument("--rscript", default="Rscript", help="Rscript executable (Linux Rscript or Windows Rscript.exe under WSL)")
    parser.add_argument("--stem-regime", choices=("outside", "inside"), default="outside",
                        help="BMS stem-edge rate regime (default: outside)")
    parser.add_argument("--metadata", type=Path, default=Path("body_length.csv"))
    parser.add_argument("--pgls-groups", type=Path, default=Path("pgls_groups.tsv"))
    args = parser.parse_args()

    stages = select_stages(
        args,
        parser
    )

    if len(set(args.seeds)) != 5:
        parser.error(
            "Five distinct seeds are required"
        )

    args.tree = args.tree.resolve()
    args.traits = args.traits.resolve()
    args.output = args.output.resolve()
    old_manifest = args.output / "step1" / "stage1_manifest.json"
    if old_manifest.is_file() and "model_name" in read_json(old_manifest):
        parser.error("Legacy output layout detected; use a new output directory or migrate first")

    if args.tags_file is not None:
        args.tags_file = args.tags_file.resolve()

    if args.model_file is not None:
        args.model_file = args.model_file.resolve()

    if args.target_clade_taxa_file is not None:
        args.target_clade_taxa_file = (
            args.target_clade_taxa_file.resolve()
        )

    require_files(
        args.tree,
        args.traits
    )

    if any(
        step in (2, 3)
        for step in stages
    ):

        if args.bt is None:
            parser.error(
                "--bt is required for Step 2 or Step 3"
            )

        args.bt = args.bt.resolve()
        require_files(args.bt)

    print("=" * 60)
    print("Ancestral body/zooid length pipeline")
    print("=" * 60)

    print(
        f"Iterations: {ITERATIONS:,}"
    )

    print(
        f"Burn-in: {BURNIN:,}"
    )

    print(
        f"Step 3 chains: {len(args.seeds)}"
    )

    print("Input measurements: raw mm; natural-log transformation: ln(mm)")

    print(
        "Missing-data handling: "
        "Step 2 = '-', Step 3 = '?'"
    )

    for step in stages:
        print(
            f"Selected: Step {step} - "
            f"{STAGE_NAMES[step]}"
        )

    for step in stages:

        print("\n" + "=" * 60)

        print(
            f"Starting Step {step}: "
            f"{STAGE_NAMES[step]}",
            flush=True
        )

        print("=" * 60)

        if step == 1:
            stage1(args)
        elif step == 2:
            stage2(args)
        elif step == 3:
            stage3(args)
        elif step == 4:
            stage4(args)
        elif step == 5:
            stage5_threshold(args)
        elif step == 6:
            stage6_branches(args)
            stage6_export(args)
        elif step == 7:
            stage7(args)
        elif step == 8:
            stage8(args)
        elif step == 9:
            stage9_comparison(args)

        print(
            f"Step {step} completed",
            flush=True
        )

    print(
        "\nAll selected stages completed.",
        flush=True
    )


if __name__ == "__main__":
    main()

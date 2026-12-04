#!/usr/bin/env python3
"""Reproducible BayesTraits V4 binary ancestral-state reconstruction (five traits).

This script analyzes FIVE binary traits, including coloniality. It generates a distinct MRCA tag for every internal node of the input
single, rooted, bifurcating NEXUS tree; runs independent ML and MCMC searches;
checks convergence and sensitivity; and exports per-node posterior probabilities.

Software: Python 3.10+, Biopython, NumPy, ArviZ, and BayesTraits V4 (external).
See README.md for limitations, input provenance, and rerunning instructions.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

from Bio import Phylo

BASE = Path(__file__).resolve().parent
TRAITS = ('coloniality', 'common_cloacal', 'peribranchial', 'vascular', 'vasal')
STATES = {
    'coloniality': ('S', 'C'),
    'common_cloacal': ('S', 'C'),
    'peribranchial': ('S', 'P'),
    'vascular': ('S', 'V'),
    'vasal': ('S', 'V'),
}
ML_RUNS = 5
MCMC_RUNS = 5
ML_TRIES = 200  # Five ML jobs, each asking BayesTraits for 200 optimizations
ITERATIONS = 10_000_000
BURNIN = 2_500_000
SAMPLE = 1_000
SAMPLES_PER_RUN = (ITERATIONS - BURNIN) // SAMPLE
LOG = 'trait_data.txt.Log.txt'
# Exact SHA-256 of the original uploaded pipeline (before the ArviZ summary fix).
# This revision changes only summary/analysis control flow; job staging,
# MCMC commands and BayesTraits execution remain unchanged.
ANALYSIS_COMPATIBLE_PREVIOUS_SCRIPT_SHA256 = '1373401e826a07ceb75ea023c230f79dcdca8e6e0d2528dc8c3860c3cd6106c0'
RATE_RE = re.compile(r'^q[A-Za-z0-9]{2}$')
NODE_RE = re.compile(r'^(N\d+)\s+P\(([^)]+)\)$')

# Explicit screening rules. They are researcher-set thresholds, not Bayes factors.
MAX_RHAT = 1.01
MIN_ESS = 500
MAX_NODE_DELTA = 0.05
MEAN_NODE_DELTA = 0.02
RATE_CAP_WARNING = 0.90
RATE_MEAN_SHIFT_WARNING = 0.20


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_tsv(path, rows, fields=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    if not rows:
        return
    fields = fields or list(rows[0])
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, delimiter='\t', fieldnames=fields,
                                extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path):
    with open(path, encoding='utf-8', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def lineage_depth(tree, node):
    return len(tree.get_path(node))


def build_node_tags(tree_file: Path, expected_tips: int):
    """Return AddTag/AddMRCA commands and a full, auditable node lookup.

    Nodes are ranked root-first, then by distance from root, topological depth,
    and alphabetically sorted descendant taxon names. A pair of representatives
    from different child subtrees uniquely identifies each MRCA in this tree.
    """
    tree = Phylo.read(str(tree_file), 'nexus')  # NEXUS TRANSLATE is supported
    if not tree.rooted:
        raise ValueError('Tree is not marked as rooted. Supply a rooted NEXUS tree.')
    terminal_nodes = tree.get_terminals()
    tip_names = [tip.name for tip in terminal_nodes]
    if len(tip_names) != expected_tips:
        raise ValueError(f'Expected {expected_tips} tips, found {len(tip_names)}')
    if any(not name or not re.fullmatch(r'[A-Za-z0-9_.-]+', name) for name in tip_names):
        raise ValueError('Tip names must be nonempty and use letters/digits/_.- only')
    if len(set(tip_names)) != len(tip_names):
        raise ValueError('Tree has duplicated terminal names')
    for node in tree.find_clades(order='level'):
        if not node.is_terminal() and len(node.clades) != 2:
            raise ValueError('Rooted, strictly bifurcating tree required; '
                             f'found {len(node.clades)} children')
        if node is not tree.root and (node.branch_length is None or
                                     not math.isfinite(node.branch_length) or
                                     node.branch_length < 0):
            raise ValueError('All nonroot branches need finite nonnegative lengths')
    internal = tree.get_nonterminals()
    if len(internal) != expected_tips - 1:
        raise ValueError(f'Expected {expected_tips-1} internal nodes, found {len(internal)}')

    def descendant_signature(node):
        return tuple(sorted(t.name for t in node.get_terminals()))

    # Always force the root first, even if a branch has zero length.
    ordered = sorted(internal,
                     key=lambda n: (0 if n is tree.root else tree.distance(tree.root, n),
                                    lineage_depth(tree, n), descendant_signature(n)))
    width = max(2, len(str(len(ordered))))
    commands, mapping = [], []
    seen_signatures = set()
    for index, node in enumerate(ordered, 1):
        node_id = f'N{index:0{width}d}'
        tag_id = f'T{index:0{width}d}'
        signature = descendant_signature(node)
        if signature in seen_signatures:
            raise ValueError(f'Duplicate internal split: {signature}')
        seen_signatures.add(signature)
        left = min(t.name for t in node.clades[0].get_terminals())
        right = min(t.name for t in node.clades[1].get_terminals())
        inferred = tree.common_ancestor([left, right])
        if inferred is not node:
            raise AssertionError(f'MRCA tag does not uniquely target {node_id}')
        commands += [f'AddTag {tag_id} {left} {right}', f'AddMRCA {node_id} {tag_id}']
        mapping.append({
            'node_id': node_id, 'tag_id': tag_id,
            'is_root': int(node is tree.root), 'distance_from_root': f'{tree.distance(tree.root, node):.12g}',
            'topological_depth': lineage_depth(tree, node),
            'n_descendant_tips': len(signature),
            'representative_tip_a': left, 'representative_tip_b': right,
            'all_descendant_tips': ','.join(signature),
        })
    if len(mapping) != len(set(row['node_id'] for row in mapping)):
        raise AssertionError('Nonunique node IDs')
    return commands, mapping, set(tip_names)


def validate_trait_file(path, trait, expected_tips):
    if not path.is_file():
        raise FileNotFoundError(f'Missing {path}. Each trait requires reviewed coding.')
    observed = {}
    for lineno, line in enumerate(path.read_text(encoding='utf-8-sig').splitlines(), 1):
        if not line.strip():
            continue
        parts = line.split()
        if len(parts) != 2:
            raise ValueError(f'{path}:{lineno}: expected TAXON STATE')
        taxon, state = parts
        if taxon in observed:
            raise ValueError(f'{path}:{lineno}: duplicate taxon {taxon}')
        if state not in (*STATES[trait], '-', '?'):
            raise ValueError(f'{path}:{lineno}: unexpected state {state!r} for {trait}')
        observed[taxon] = state
    missing = expected_tips - observed.keys()
    extra = observed.keys() - expected_tips
    if missing or extra:
        raise ValueError(f'{path}: taxa mismatch; missing={sorted(missing)}, extra={sorted(extra)}')
    counts = {s: sum(state == s for state in observed.values()) for s in STATES[trait]}
    counts['missing'] = sum(s in ('-', '?') for s in observed.values())
    if min(counts[s] for s in STATES[trait]) == 0:
        raise ValueError(f'{path}: both observed states are required: {counts}')
    return {'trait': trait, 'sha256': sha(path), **counts, 'n_tips': len(observed)}


def tree_and_data(inputs, results, traits, expected_tips, max_u=100):
    tree_path = inputs / 'tree.nexus'
    if not tree_path.is_file():
        raise FileNotFoundError(f'Missing {tree_path}')
    commands, lookup, tips = build_node_tags(tree_path, expected_tips)
    manifest = [validate_trait_file(inputs / trait / 'trait_data.txt', trait, tips)
                for trait in traits]
    results.mkdir(parents=True, exist_ok=True)
    # An existing run directory can never be repurposed for different topology.
    tag_path = results / 'node_commands.txt'
    new_tags = '\n'.join(commands) + '\n'
    if tag_path.exists() and tag_path.read_text(encoding='utf-8') != new_tags:
        raise RuntimeError('Generated node commands changed. Use a NEW --results-dir.')
    if not tag_path.exists():
        tag_path.write_text(new_tags, encoding='utf-8')
    lookup_path = results / 'node_lookup.tsv'
    if lookup_path.exists() and read_tsv(lookup_path) != [{k: str(v) for k, v in r.items()} for r in lookup]:
        raise RuntimeError('Existing node_lookup.tsv differs; use a NEW --results-dir.')
    write_tsv(lookup_path, lookup)
    new_manifest = {'tree_sha256': sha(tree_path), 'traits': manifest,
                    'parameters': {'max_u': max_u, 'ml_runs': ML_RUNS, 'ml_tries_per_run': ML_TRIES,
                                   'mcmc_runs': MCMC_RUNS, 'iterations': ITERATIONS,
                                   'burnin': BURNIN, 'sample': SAMPLE,
                                   'max_rhat': MAX_RHAT, 'min_ess': MIN_ESS,
                                   'max_node_delta': MAX_NODE_DELTA,
                                   'mean_node_delta': MEAN_NODE_DELTA}}
    manifest_path = results / 'input_manifest.json'
    if manifest_path.exists():
        old = json.loads(manifest_path.read_text(encoding='utf-8'))
        if old != new_manifest:
            raise RuntimeError('Input/parameter hashes changed; use a NEW --results-dir.')
    else:
        manifest_path.write_text(json.dumps(new_manifest, indent=2, ensure_ascii=False) + '\n',
                                 encoding='utf-8')
    return commands, lookup


def ml_commands(tags, trait, replicate):
    # Deterministic, independent ML optimization streams.
    i = TRAITS.index(trait)
    seed = 41400000 + i * 1_000_000 + replicate
    return '\n'.join(['1', '1', f'Seed {seed}', *tags, f'MLTries {ML_TRIES}',
                      'MLMaxEval 20000', 'MLTol 0.000001', 'Run', ''])


def mcmc_commands(tags, u, trait, replicate):
    # Original four traits retain the original index/seed scheme; coloniality gets a new slot.
    old_order = ('common_cloacal', 'peribranchial', 'vascular', 'vasal', 'coloniality')
    i = old_order.index(trait)
    seed = 51600000 + i * 1_000_000 + int(u) * 100 + replicate
    return '\n'.join(['1', '2', f'PriorAll uniform 0 {u}', f'Seed {seed}',
                      f'Iterations {ITERATIONS}', f'Burnin {BURNIN}',
                      f'Sample {SAMPLE}', *tags, 'Run', ''])


def job_folder(results, kind, trait, index, u=None):
    if kind == 'ml':
        return results / 'ML' / trait / f'run{index:02d}'
    return results / 'Binary_ASR_prior_grid' / f'U{u}' / 'MCMC' / trait / f'run{index:02d}'


def stage_job(inputs, results, trait, kind, k, commands, u=None):
    folder = job_folder(results, kind, trait, k, u)
    folder.mkdir(parents=True, exist_ok=True)
    for name, source in {'tree.nexus': inputs / 'tree.nexus',
                         'trait_data.txt': inputs / trait / 'trait_data.txt'}.items():
        dest = folder / name
        if dest.exists() and sha(dest) != sha(source):
            raise RuntimeError(f'Changed {name} in existing job: {folder}. Fresh results directory required.')
        if not dest.exists():
            shutil.copyfile(source, dest)
    cmd_file = folder / 'commands.txt'
    if cmd_file.exists() and cmd_file.read_text(encoding='utf-8') != commands:
        raise RuntimeError(f'Commands changed in {folder}; use fresh --results-dir')
    if not cmd_file.exists():
        cmd_file.write_text(commands, encoding='utf-8')
    return folder


# BayesTraits V4 can print adjacent fixed-precision columns without a tab or
# space (e.g. "1.0000000.000000"), particularly when many MRCA tags are used.
# Parse the explicit header fields rather than relying exclusively on tabs.
BT_HEADER_FIELD = re.compile(
    r'Tree\s+No|Iteration|Lh|q[A-Za-z0-9]{2}|(?:Root|N\d+)\s+P\([A-Za-z0-9]+\)'
)
BT_NUMERIC_FIELD = re.compile(
    r'[+-]?(?:\d+(?:\.\d+)?|\.\d+)[eE][+-]?\d+'
    r'|[+-]?\d+\.\d{6}'
    r'|[+-]?\d+'
)


def _bayestraits_header(line):
    """Parse the ML/MCMC table header even when columns touch each other."""
    line = line.strip()
    matches = list(BT_HEADER_FIELD.finditer(line))
    if not matches or matches[0].start() != 0 or matches[0].group() not in ('Tree No', 'Iteration'):
        return None
    start = 0
    names = []
    for m in matches:
        if line[start:m.start()].strip():
            return None  # Unknown columns: never misassign data silently.
        names.append(' '.join(m.group().split()))
        start = m.end()
    if line[start:].strip() or 'Lh' not in names or len(names) != len(set(names)):
        return None
    return names


def _bayestraits_numeric_row(line, expected):
    """Read ordinary delimited numbers or BayesTraits' fused 6-decimal fields.

    The fixed-six-decimal fallback is deliberately strict: any unexpected data
    or number of columns raises, rather than shifting node probabilities.
    """
    ordinary = line.split()
    if len(ordinary) == expected:
        try:
            return [float(x) for x in ordinary]
        except ValueError:
            return None
    matches = list(BT_NUMERIC_FIELD.finditer(line))
    if len(matches) != expected:
        return None
    end = 0
    for m in matches:
        if line[end:m.start()].strip():
            return None
        end = m.end()
    if line[end:].strip():
        return None
    try:
        return [float(m.group()) for m in matches]
    except ValueError:
        return None


def log_rows(path):
    """Read BayesTraits V4 numeric logs, including adjacent fixed-width fields."""
    if not path.is_file():
        raise ValueError(f'Missing BayesTraits log: {path}')
    header = None
    rows = []
    bad_rows = 0
    with path.open(encoding='utf-8', errors='replace') as handle:
        for line in handle:
            parsed_header = _bayestraits_header(line)
            if parsed_header is not None:
                header = parsed_header
                rows = []
                bad_rows = 0
                continue
            if header is None:
                continue
            stripped = line.strip()
            # Data rows begin with the tree index (ML) or iteration (MCMC).
            # Ignore non-tabular narrative/footer lines.
            if not re.match(r'^\d+(?:\s|$)', stripped):
                continue
            values = _bayestraits_numeric_row(stripped, len(header))
            if values is None:
                bad_rows += 1
                continue
            if not all(math.isfinite(x) for x in values):
                raise ValueError(f'Non-finite value in BayesTraits log: {path}')
            rows.append(values)
    if not header or not rows:
        raise ValueError(f'No parseable numeric table (or column-count mismatch) in: {path}; '
                         f'header_columns={len(header) if header else 0}, '
                         f'unparsed_numeric_rows={bad_rows}')
    if bad_rows:
        raise ValueError(f'{bad_rows} numeric data rows could not be parsed in {path}; '
                         f'expected {len(header)} columns, parsed {len(rows)} rows. '
                         'Check output precision/format before interpreting probabilities.')
    return header, rows

def ml_parse(path):
    header, rows = log_rows(path)
    rates = [col for col in header if RATE_RE.match(col)]
    if len(rates) != 2:
        raise ValueError(f'Expected exactly two transition rates; found {rates}: {path}')
    row = dict(zip(header, rows[-1]))
    return row


def mcmc_complete(path):
    if not path.is_file():
        return False
    with path.open('rb') as f:
        f.seek(0, 2)
        length = f.tell()
        f.seek(max(0, length - 131072))
        tail = f.read().decode(errors='replace')
    return any(re.match(rf'^\s*{ITERATIONS}(?:\s|$)', line) for line in tail.splitlines())

def find_binary(exe):
    guess = Path(exe).expanduser()
    if '/' in exe or guess.is_file():
        path = guess.resolve()
        if not path.is_file() or not os.access(path, os.X_OK):
            raise RuntimeError(f'Executable not found or executable permission missing: {path}')
        return str(path)
    path = shutil.which(exe)
    if not path:
        raise RuntimeError('BayesTraits V4 executable not found; provide --exe /path/to/BayesTraitsV4')
    return str(Path(path).resolve())


def run_job(folder, kind, exe):
    marker, log = folder / 'complete.ok', folder / LOG
    if marker.exists():
        valid = ml_parse(log) if kind == 'ml' else mcmc_complete(log)
        if valid:
            print('SKIP', folder, flush=True)
            return
        raise RuntimeError(f'Invalid completed run: {folder}')
    if log.exists() or (folder / 'stdout.txt').exists():
        raise RuntimeError(f'Partial run exists at {folder}; inspect it before manually removing that job folder')
    print('RUN ', folder, flush=True)
    with (folder / 'commands.txt').open('rb') as stdin, \
         (folder / 'stdout.txt').open('wb') as stdout, \
         (folder / 'stderr.txt').open('wb') as stderr:
        exit_code = subprocess.run([exe, 'tree.nexus', 'trait_data.txt'],
                                   stdin=stdin, stdout=stdout, stderr=stderr,
                                   cwd=folder, check=False).returncode
    if exit_code != 0 or not log.is_file() or (kind == 'mcmc' and not mcmc_complete(log)):
        raise RuntimeError(f'BayesTraits {kind} failed (exit {exit_code}): {folder}')
    if kind == 'ml':
        ml_parse(log)
    marker.write_text('SUCCESS\n', encoding='utf-8')


def summarize_ml(results, traits):
    summaries = []
    ml_node_records = []
    ml_favored_records = []
    for trait in traits:
        runs = []
        for i in range(1, ML_RUNS + 1):
            data = ml_parse(job_folder(results, 'ml', trait, i) / LOG)
            runs.append({'trait': trait, 'run': i, **data})
        write_tsv(results / 'ML' / trait / 'ml_all_runs.tsv', runs)
        best = max(runs, key=lambda r: r['Lh'])
        rates = sorted(k for k in best if RATE_RE.match(k))
        diff = max(x['Lh'] for x in runs) - min(x['Lh'] for x in runs)
        # Includes ONLY tagged NXX ancestral node columns (no unrequested extra Root/duplicates).
        node_cols = [k for k in best if NODE_RE.match(k)]
        max_node_prob_delta = max((max(float(x[c]) for x in runs) -
                                   min(float(x[c]) for x in runs) for c in node_cols), default=0)
        for node in sorted(set(NODE_RE.match(c)[1] for c in node_cols)):
            probabilities = {}
            for state in STATES[trait]:
                col = f'{node} P({state})'
                if col not in best:
                    raise ValueError(f'Missing ML ancestral state column: {trait} {col}')
                probabilities[state] = float(best[col])
            favored = max(STATES[trait], key=lambda state: probabilities[state])
            for state, probability in probabilities.items():
                record = {'trait': trait, 'node': node, 'state': state,
                          'ml_probability': probability, 'favored_state': favored,
                          'favored_probability': probabilities[favored],
                          'best_ml_run': best['run']}
                ml_node_records.append(record)
                if state == favored:
                    ml_favored_records.append(record)
        summaries.append({'trait': trait, 'best_run': best['run'],
                          'best_logLik': best['Lh'], 'rate_1': rates[0],
                          'estimate_1': best[rates[0]], 'rate_2': rates[1],
                          'estimate_2': best[rates[1]],
                          'max_ML_rate': max(best[k] for k in rates),
                          'max_logLik_diff': diff, 'max_node_prob_diff': max_node_prob_delta,
                          'ml_warning': 'DIFFERENT_ML_OPTIMA' if diff > 1e-5 or max_node_prob_delta > 1e-4 else ''})
    write_tsv(results / 'ml_summary.tsv', summaries)
    write_tsv(results / 'ml_best_ancestral_state_probabilities.tsv', ml_node_records)
    write_tsv(results / 'ml_best_favored_ancestral_states.tsv', ml_favored_records)
    return summaries


def candidate_u(max_rate, max_u):
    if max_rate < 0 or not math.isfinite(max_rate):
        raise ValueError(f'Invalid ML transition rate: {max_rate}')
    pool = [5, 10, 20] + list(range(40, max_u + 1, 20))
    return [u for u in pool if u >= max_rate - 1e-8]


def make_plan(inputs, results, tags, ml_summary, max_u):
    plans = []
    for row in ml_summary:
        trait = row['trait']
        eligible = candidate_u(float(row['max_ML_rate']), max_u)
        status = 'READY' if len(eligible) >= 2 else 'INSUFFICIENT_PRIOR_BOUNDS'
        plans.append({'trait': trait, 'max_ML_rate': row['max_ML_rate'],
                      'tested_U': ','.join(map(str, eligible)), 'status': status})
        for u in eligible:
            for k in range(1, MCMC_RUNS + 1):
                stage_job(inputs, results, trait, 'mcmc', k, mcmc_commands(tags, u, trait, k), u)
    write_tsv(results / 'prior_grid_plan.tsv', plans)
    if any(p['status'] != 'READY' for p in plans):
        raise RuntimeError('At least one trait has fewer than two eligible U bounds: increase --max-u, '
                           'then use a NEW results directory to retain a complete immutable design')
    return plans


def analyze_prior(results, traits, node_lookup, outdir=None):
    """Summarize completed BayesTraits logs for the selected traits only."""
    import numpy as np
    import arviz as az

    plan = {r['trait']: r for r in read_tsv(results / 'prior_grid_plan.tsv')}
    target_nodes = [n['node_id'] for n in node_lookup]
    all_states, all_rates, all_diagnostics, all_compares = [], [], [], []
    selected_states, selected_favored, selected_rates, selections = [], [], [], []
    status = []

    for trait in traits:
        u_grid = [int(x) for x in plan[trait]['tested_U'].split(',')]
        models = {}
        for u in u_grid:
            headers, traces = None, []
            for k in range(1, MCMC_RUNS + 1):
                job = job_folder(results, 'mcmc', trait, k, u)
                if not (job / 'complete.ok').is_file():
                    raise RuntimeError(f'Missing completion marker for {job}')
                header, rows = log_rows(job / LOG)
                if not mcmc_complete(job / LOG):
                    raise RuntimeError(f'Incomplete MCMC run {job}')
                if len(rows) != SAMPLES_PER_RUN:
                    raise RuntimeError(f'{job}: expected {SAMPLES_PER_RUN} draws, observed {len(rows)}')
                if headers is not None and headers != header:
                    raise RuntimeError(f'MCMC headers differ across runs at {job}')
                headers = header
                traces.append(np.asarray(rows, dtype=np.float64))
                status.append({'trait': trait, 'prior_set': f'U{u}', 'run': f'run{k:02d}',
                               'status': 'DONE', 'samples': len(rows),
                               'last_iteration': ITERATIONS,
                               'source': str(job.relative_to(results))})
            matrix = np.stack(traces, axis=0)
            assert matrix.shape[0] == MCMC_RUNS and matrix.shape[1] == SAMPLES_PER_RUN
            rate_cols = [c for c in headers if RATE_RE.match(c)]
            if len(rate_cols) != 2:
                raise RuntimeError(f'Expected two qXY parameters, found {rate_cols} for {trait} U{u}')
            columns = [c for c in headers if NODE_RE.match(c)]
            nodes_to_states = defaultdict(set)
            for col in columns:
                match = NODE_RE.match(col)
                nodes_to_states[match[1]].add(match[2])
            expected = set(target_nodes)
            if set(nodes_to_states) != expected:
                raise RuntimeError(f'Node mismatch: {trait} U{u}: '
                                   f'missing={sorted(expected-set(nodes_to_states))}, '
                                   f'extra={sorted(set(nodes_to_states)-expected)}')
            if any(node_states != set(STATES[trait]) for node_states in nodes_to_states.values()):
                raise RuntimeError(f'Wrong state names in MCMC output for {trait} U{u}')
            selected_cols = rate_cols + columns
            idx = [headers.index(c) for c in selected_cols]
            values = matrix[:, :, idx]
            # ArviZ accepts a 2D array (chain, draw) for one parameter.
            # Compute each diagnostic separately, preserving parameter order.
            # A 3D ndarray (chain, draw, parameter) raises TypeError in ArviZ.
            rhat = np.asarray([float(az.rhat(values[:, :, i], method='rank'))
                               for i in range(values.shape[2])])
            ess_bulk = np.asarray([float(az.ess(values[:, :, i], method='bulk'))
                                   for i in range(values.shape[2])])
            ess_tail = np.asarray([float(az.ess(values[:, :, i], method='tail', prob=(0.05, 0.95)))
                                   for i in range(values.shape[2])])
            metrics = {col: (float(rhat[i]), float(ess_bulk[i]), float(ess_tail[i]))
                       for i, col in enumerate(selected_cols)}
            if not all(math.isfinite(v) for metric in metrics.values() for v in metric):
                raise RuntimeError(f'Nonfinite diagnostic: {trait} U{u}')
            converged = all(x[0] < MAX_RHAT and x[1] >= MIN_ESS and x[2] >= MIN_ESS
                            for x in metrics.values())
            rate_records = []
            for col in rate_cols:
                val = matrix[:, :, headers.index(col)]
                q = np.quantile(val.reshape(-1), [0.025, 0.5, 0.975])
                means = np.mean(val, axis=1)
                dr, eb, et = metrics[col]
                record = {'trait': trait, 'upper': u, 'prior_set': f'U{u}',
                          'prior_spec': f'PriorAll uniform 0 {u}', 'parameter': col,
                          'mean': float(np.mean(val)), 'median': float(q[1]),
                          'p025': float(q[0]), 'p975': float(q[2]),
                          'rhat': dr, 'ess_bulk': eb, 'ess_tail': et,
                          'min_run_mean': float(means.min()), 'max_run_mean': float(means.max()),
                          'n_runs': MCMC_RUNS, 'draws_per_run': SAMPLES_PER_RUN}
                all_rates.append(record)
                rate_records.append(record)
            state_records = []
            means_by_node = {}
            favored_by_node = {}
            for node in target_nodes:
                dist = {}
                for state in STATES[trait]:
                    col = f'{node} P({state})'
                    vals = matrix[:, :, headers.index(col)]
                    if np.any((vals < -1e-6) | (vals > 1 + 1e-6)):
                        raise RuntimeError(f'Invalid probability at {col}')
                    mean_by_run = np.mean(vals, axis=1)
                    rh, eb, et = metrics[col]
                    dist[state] = (float(np.mean(vals)), float(mean_by_run.min()),
                                   float(mean_by_run.max()), rh, eb, et)
                if abs(sum(dist[s][0] for s in STATES[trait]) - 1) > 0.005:
                    raise RuntimeError(f'State probabilities do not sum to 1 at {trait} U{u} {node}')
                favored = max(STATES[trait], key=lambda s: dist[s][0])
                favored_by_node[node] = favored
                for state in STATES[trait]:
                    m, rmin, rmax, rh, eb, et = dist[state]
                    state_records.append({'trait': trait, 'upper': u, 'prior_set': f'U{u}',
                                          'prior_spec': f'PriorAll uniform 0 {u}',
                                          'node': node, 'state': state,
                                          'posterior_probability': m, 'favored_state': favored,
                                          'favored_probability': dist[favored][0],
                                          'min_run_mean': rmin, 'max_run_mean': rmax,
                                          'rhat': rh, 'ess_bulk': eb, 'ess_tail': et})
                    means_by_node[(node, state)] = m
            all_states.extend(state_records)
            cap_rates = [r['parameter'] for r in rate_records if r['p975'] / u >= RATE_CAP_WARNING]
            max_p975_over_u = max(float(r['p975'])/u for r in rate_records)
            all_diagnostics.append({'trait': trait, 'upper': u,
                                    'status': 'CONVERGED' if converged else 'FAILED_CONVERGENCE',
                                    'max_rhat': max(v[0] for v in metrics.values()),
                                    'min_bulk_ess': min(v[1] for v in metrics.values()),
                                    'min_tail_ess': min(v[2] for v in metrics.values()),
                                    'max_p975_over_U': max_p975_over_u,
                                    'cap_suspected_rates': ','.join(cap_rates)})
            models[u] = {'converged': converged, 'rates': rate_records,
                         'states': state_records, 'prob': means_by_node,
                         'favored': favored_by_node, 'cap_rates': cap_rates}
            print(f'ANALYZED {trait} U={u}: '
                  f'{"PASS" if converged else "FAIL"}', flush=True)
        for idx, small_u in enumerate(u_grid):
            left = models[small_u]
            for large_u in u_grid[idx+1:]:
                right = models[large_u]
                differences = [abs(left['prob'][node] - right['prob'][node])
                               for node in sorted(left['prob'])]
                changed = [n for n in target_nodes if left['favored'][n] != right['favored'][n]]
                rate_shift = []
                for x, y in zip(left['rates'], right['rates']):
                    denom = max(abs(float(x['mean'])), abs(float(y['mean'])), 1e-12)
                    delta = abs(float(x['mean']) - float(y['mean'])) / denom
                    if delta >= RATE_MEAN_SHIFT_WARNING:
                        rate_shift.append(f"{x['parameter']}:{delta:.3f}")
                maximum = float(max(differences))
                mean = float(sum(differences)/len(differences))
                stable = (left['converged'] and right['converged'] and
                          not changed and maximum <= MAX_NODE_DELTA and
                          mean <= MEAN_NODE_DELTA)
                all_compares.append({'trait': trait, 'smaller_U': small_u,
                                     'larger_U': large_u,
                                     'max_abs_node_delta': maximum,
                                     'mean_abs_node_delta': mean,
                                     'changed_favored_nodes': ','.join(changed),
                                     'num_state_columns': len(differences),
                                     'stable': stable,
                                     'rate_changes': ','.join(rate_shift)})
        converged_u = [u for u in u_grid if models[u]['converged']]
        eligible = []
        for u in converged_u:
            larger = [v for v in converged_u if v > u]
            # Do not treat the largest tested U as "stable" without a larger comparator.
            if not larger:
                continue
            comparison = [x for x in all_compares if x['trait'] == trait and
                          x['smaller_U'] == u and x['larger_U'] in larger]
            if len(comparison) == len(larger) and all(x['stable'] for x in comparison):
                eligible.append(u)
        chosen = min(eligible) if eligible else None
        if chosen is None:
            selections.append({'trait': trait, 'selection_status': 'NO_STABLE_PRIOR',
                               'selected_U': '', 'number_converged_bounds': len(converged_u),
                               'warnings': 'Expand prior grid or review model/trace diagnostics'})
            continue
        next_ = models[chosen]
        comparisons = [x for x in all_compares if x['trait'] == trait and
                       x['smaller_U'] == chosen and x['larger_U'] > chosen and
                       models[x['larger_U']]['converged']]
        warnings = []
        if next_['cap_rates']:
            warnings.append('RATE_UPPER_BOUND_SENSITIVITY:' + ','.join(next_['cap_rates']))
        if any(c['rate_changes'] for c in comparisons):
            warnings.append('RATE_POSTERIOR_SHIFTS_WITH_U')
        selections.append({'trait': trait, 'selection_status': 'SELECTED',
                           'selected_U': chosen,
                           'number_converged_bounds': len(converged_u),
                           'number_larger_comparisons': len(comparisons),
                           'max_node_delta_to_any_larger': max(x['max_abs_node_delta'] for x in comparisons),
                           'mean_node_delta_to_any_larger': max(x['mean_abs_node_delta'] for x in comparisons),
                           'warnings': '; '.join(warnings),
                           'explanation': 'Smallest converged U stable against ALL larger converged tested U values'})
        selected_states.extend(next_['states'])
        selected_rates.extend(next_['rates'])
        selected_favored.extend([r for r in next_['states'] if r['state'] == r['favored_state']])

    out = Path(outdir) if outdir is not None else results / 'Broad_Bayesian_Prior_Selection_v2'
    write_tsv(out / 'run_status.tsv', status)
    write_tsv(out / 'all_ancestral_state_probabilities.tsv', all_states)
    write_tsv(out / 'all_transition_rate_posteriors.tsv', all_rates)
    write_tsv(out / 'prior_selection_diagnostics.tsv', all_diagnostics)
    write_tsv(out / 'all_prior_comparisons.tsv', all_compares)
    write_tsv(out / 'prior_selection.tsv', selections)
    write_tsv(out / 'selected_ancestral_state_probabilities.tsv', selected_states)
    write_tsv(out / 'selected_favored_ancestral_states.tsv', selected_favored)
    write_tsv(out / 'selected_transition_rate_posteriors.tsv', selected_rates)
    if any(x['selection_status'] != 'SELECTED' for x in selections):
        raise RuntimeError('At least one trait has no defensible selected prior. See prior_selection.tsv')
    print('Results written to:', out)


def load_prepared_analysis(inputs, results, traits, expected_tips, max_u):
    """Read a prepared five-trait run WITHOUT rewriting its input manifests.

    An interim one-trait summary must not rewrite input_manifest.json,
    prior_grid_plan.tsv, ml_summary.tsv, or other full-run provenance files.
    """
    manifest_path = results / 'input_manifest.json'
    lookup_path = results / 'node_lookup.tsv'
    plan_path = results / 'prior_grid_plan.tsv'
    for path in (manifest_path, lookup_path, plan_path):
        if not path.is_file():
            raise FileNotFoundError(f'Missing prepared analysis input: {path}')
    manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
    tree_file = inputs / 'tree.nexus'
    if not tree_file.is_file() or sha(tree_file) != manifest['tree_sha256']:
        raise RuntimeError('Input tree differs from the recorded analysis manifest')
    recorded_traits = {row['trait']: row for row in manifest['traits']}
    for trait in traits:
        trait_file = inputs / trait / 'trait_data.txt'
        if trait not in recorded_traits or not trait_file.is_file():
            raise RuntimeError(f'Trait {trait} is absent from the prepared analysis')
        if sha(trait_file) != recorded_traits[trait]['sha256']:
            raise RuntimeError(f'Coding for {trait} differs from the recorded analysis manifest')
    parameters = manifest['parameters']
    if int(parameters['max_u']) != max_u:
        raise RuntimeError('Provided --max-u differs from recorded analysis settings')
    if int(parameters['mcmc_runs']) != MCMC_RUNS or int(parameters['iterations']) != ITERATIONS or \
       int(parameters['burnin']) != BURNIN or int(parameters['sample']) != SAMPLE:
        raise RuntimeError('MCMC settings differ from the recorded analysis manifest')
    lookup = read_tsv(lookup_path)
    if len(lookup) != expected_tips - 1 or len(set(row['node_id'] for row in lookup)) != len(lookup):
        raise RuntimeError('Stored node lookup has unexpected count or duplicated node IDs')
    plan_traits = {row['trait'] for row in read_tsv(plan_path)}
    if any(trait not in plan_traits for trait in traits):
        raise RuntimeError('Selected trait is missing from prior_grid_plan.tsv')
    return lookup


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--inputs', type=Path, default=BASE/'inputs')
    parser.add_argument('--results-dir', type=Path, default=BASE/'results_five_traits')
    parser.add_argument('--exe', default='BayesTraitsV4')
    parser.add_argument('--stage', choices=('all', 'prepare-ml', 'ml', 'mcmc', 'analyze'), default='all')
    parser.add_argument('--max-u', type=int, default=100)
    parser.add_argument('--expected-tips', type=int, default=42)
    parser.add_argument('--traits', nargs='+', choices=TRAITS, default=list(TRAITS))
    args = parser.parse_args(argv)
    if not 40 <= args.max_u <= 1000 or args.max_u % 20:
        parser.error('--max-u must be a multiple of 20 in the range 40..1000')
    traits = tuple(t for t in TRAITS if t in args.traits)
    inputs = args.inputs.expanduser().resolve()
    results = args.results_dir.expanduser().resolve()
    if results == inputs or results == BASE or inputs in results.parents:
        raise ValueError('Results directory must be separate from inputs and project root')
    if args.stage == 'analyze':
        node_lookup = load_prepared_analysis(inputs, results, traits, args.expected_tips, args.max_u)
        if len(traits) == len(TRAITS):
            # Preserve the established full-analysis output location.
            output_dir = results / 'Broad_Bayesian_Prior_Selection_v2'
        else:
            # Avoid overwriting or mixing full and interim summaries.
            output_dir = results / 'interim_summaries' / '_'.join(traits)
        analyze_prior(results, traits, node_lookup, outdir=output_dir)
        return
    tags, node_lookup = tree_and_data(inputs, results, traits, args.expected_tips, args.max_u)
    for trait in traits:
        for k in range(1, ML_RUNS + 1):
            stage_job(inputs, results, trait, 'ml', k, ml_commands(tags, trait, k))
    if args.stage == 'prepare-ml':
        print('Prepared ML commands, node_lookup.tsv, and input_manifest.json in', results)
        return
    exe = find_binary(args.exe) if args.stage in ('all', 'ml', 'mcmc') else None
    if exe:
        manifest_path = results / 'software_manifest.json'
        new_info = {'bayestraits_executable_sha256': sha(Path(exe)),
                    'script_sha256': sha(Path(__file__)),
                    'python': platform.python_version()}
        if manifest_path.is_file():
            old_info = json.loads(manifest_path.read_text())
            same_runtime = (old_info.get('bayestraits_executable_sha256') == new_info['bayestraits_executable_sha256']
                            and old_info.get('python') == new_info['python'])
            same_script = old_info.get('script_sha256') == new_info['script_sha256']
            compatible_summary_fix = (old_info.get('script_sha256') == ANALYSIS_COMPATIBLE_PREVIOUS_SCRIPT_SHA256)
            if not same_runtime or not (same_script or compatible_summary_fix):
                raise RuntimeError('Executable or incompatible script changed; use a fresh results directory.')
            if compatible_summary_fix and not same_script:
                print('NOTE: continuing runs prepared with the original pipeline; '
                      'only the analysis-stage implementation was revised.', flush=True)
                # Keep the original manifest hash for a truthful audit trail.
        else:
            manifest_path.write_text(json.dumps(new_info, indent=2) + '\n')
    if args.stage in ('all', 'ml'):
        for trait in traits:
            for k in range(1, ML_RUNS + 1):
                run_job(job_folder(results, 'ml', trait, k), 'ml', exe)
    ml_summary = summarize_ml(results, traits)
    plan = make_plan(inputs, results, tags, ml_summary, args.max_u)
    for x in plan:
        print(f"{x['trait']}: ML max rate={float(x['max_ML_rate']):.5g}; U={x['tested_U']}")
    if args.stage == 'ml':
        return
    if args.stage in ('all', 'mcmc'):
        for row in plan:
            for u in map(int, row['tested_U'].split(',')):
                for k in range(1, MCMC_RUNS + 1):
                    run_job(job_folder(results, 'mcmc', row['trait'], k, u), 'mcmc', exe)
    if args.stage == 'all':
        analyze_prior(results, traits, node_lookup)


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        sys.exit(1)

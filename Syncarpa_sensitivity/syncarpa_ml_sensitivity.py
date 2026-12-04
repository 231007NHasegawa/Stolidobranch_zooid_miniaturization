#!/usr/bin/env python3
"""BayesTraits V4 ML sensitivity analysis for coloniality coding of Syncarpa composita.

Requires binary_trait.py in the adjacent Binary_trait_ASR directory (and Biopython).
Three variants: C (colonial), - (unknown), S (solitary). All 41 internal
nodes are compared. ML settings and node-tagging match binary_trait.py.

Commands (single line each):
  python syncarpa_ml_sensitivity.py --stage prepare
  python syncarpa_ml_sensitivity.py --stage all --exe ./BayesTraitsV4
  python syncarpa_ml_sensitivity.py --stage analyze
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'Binary_trait_ASR'))

try:
    import binary_trait as core
except ImportError as exc:
    raise SystemExit('ERROR: Ensure Binary_trait_ASR/binary_trait.py and Biopython are available.') from exc

SCENARIOS = {'colonial': 'C', 'unknown': '-', 'solitary': 'S'}
TIP = 'Syncarpa_composita'
LOG = 'trait_data.txt.Log.txt'
NODE_COLUMN = re.compile(r'^N\d+ P\(([CS])\)$')
BASE = Path(__file__).resolve().parent


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save_table(path: Path, rows: list[dict], columns=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise RuntimeError(f'No rows to save: {path}')
    cols = columns or list(rows[0].keys())
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=cols, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def assert_same_file(path: Path, content: str):
    if path.exists() and path.read_text(encoding='utf-8') != content:
        raise RuntimeError(f'Existing output differs: {path}. Choose a new --results-dir.')
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding='utf-8')


def parse_data_file(path: Path, tips: set[str]):
    lines = path.read_text(encoding='utf-8-sig').splitlines()
    result = {}
    for i, line in enumerate(lines, 1):
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != 2:
            raise ValueError(f'{path}:{i}: expected TAXON STATE')
        name, state = fields
        if name in result:
            raise ValueError(f'Duplicate taxon {name} at {path}:{i}')
        if state not in ('S', 'C', '-'):
            raise ValueError(f'Unexpected coding {state!r} in {path}:{i}; expected S, C, or -')
        result[name] = state
    if set(result) != tips:
        raise ValueError(f'Taxon mismatch: missing={sorted(tips-set(result))}; extra={sorted(set(result)-tips)}')
    if result.get(TIP) != 'C':
        raise ValueError(f'The CURRENT coloniality baseline must code {TIP} as C, got {result.get(TIP)}')
    if not {'S', 'C'} <= set(result.values()):
        raise ValueError('Both S and C must be present among observed tips')
    return result


def node_parents(lookup):
    sets = {r['node_id']: set(r['all_descendant_tips'].split(',')) for r in lookup}
    parents = {}
    for child, desc in sets.items():
        supersets = [n for n, s in sets.items() if desc < s]
        parents[child] = min(supersets, key=lambda n: len(sets[n])) if supersets else None
    return parents


def derive_focal_nodes(lookup):
    desc = {r['node_id']: set(r['all_descendant_tips'].split(',')) for r in lookup}
    parents = node_parents(lookup)
    clade_a = {
        'Botrylloides_diegensis', 'Botrylloides_sp', 'Botrylloides_violaceus',
        'Botryllus_schlosseri', 'Distomus_variolosus', 'Eusynstyela_latericius',
        'Eusynstyela_misakiensis', 'Eusynstyela_tincta', 'Stolonica_socialis',
        'Symplegma_systematica',
    }
    sync_mrca = {'Dendrodoa_aggregata', TIP}
    def exact_node(tips, description):
        matches = [n for n, x in desc.items() if x == tips]
        if len(matches) != 1:
            raise RuntimeError(f'Could not uniquely identify {description}: found {matches}. Verify the tree is the original 42-OTU topology.')
        return matches[0]
    root = [r['node_id'] for r in lookup if int(r['is_root'])]
    if len(root) != 1:
        raise RuntimeError('Expected one root node')
    a = exact_node(clade_a, 'Clade A LCA')
    s = exact_node(sync_mrca, 'Syncarpa + Dendrodoa aggregata MRCA')
    pairs = [
        (root[0], 'Root (42 OTUs)'),
        (parents[a], 'Immediately ancestral to Clade A'),
        (a, 'Clade A LCA'),
        (parents[s], 'Parent of Syncarpa+Dendrodoa MRCA'),
        (s, 'Syncarpa+Dendrodoa aggregata MRCA'),
    ]
    if any(node is None for node, _ in pairs):
        raise RuntimeError('A focal node unexpectedly has no parent')
    return dict(pairs), parents


def prepare(args):
    tree = args.tree.expanduser().resolve()
    data = args.data.expanduser().resolve()
    results = args.results_dir.expanduser().resolve()
    if not tree.is_file() or not data.is_file():
        raise FileNotFoundError(f'Missing tree or coloniality data: {tree}, {data}')
    if results in (tree.parent, data.parent, BASE) or results == data or results == tree:
        raise ValueError('Results directory must be separate from the input directories')
    tags, lookup, tips = core.build_node_tags(tree, args.expected_tips)
    original = parse_data_file(data, tips)
    focal, parents = derive_focal_nodes(lookup)
    manifest = {
        'tree': str(tree), 'tree_sha256': sha(tree),
        'baseline_data': str(data), 'baseline_data_sha256': sha(data),
        'target_taxon': TIP, 'original_state': original[TIP],
        'scenarios': SCENARIOS, 'runs_per_scenario': args.runs,
        'ml_tries_per_run': args.ml_tries, 'ml_maxeval': 20000,
        'ml_tol': 0.000001, 'seed_base': 41400000,
        'node_count': len(lookup), 'core_module_sha256': sha(Path(core.__file__)),
        'focal_node_labels': focal,
    }
    manifest_file = results / 'input_manifest.json'
    manifest_content = json.dumps(manifest, ensure_ascii=False, indent=2) + '\n'
    assert_same_file(manifest_file, manifest_content)
    tags_content = '\n'.join(tags) + '\n'
    assert_same_file(results / 'node_commands.txt', tags_content)
    save_table(results / 'node_lookup.tsv', [
        {**item, 'parent_node_id': parents[item['node_id']],
         'focal_role': focal.get(item['node_id'], '')} for item in lookup
    ])
    manifest_hashes = []
    for scenario, state in SCENARIOS.items():
        for replicate in range(1, args.runs + 1):
            folder = results / 'ML' / scenario / f'run{replicate:02d}'
            folder.mkdir(parents=True, exist_ok=True)
            new_data = original.copy()
            new_data[TIP] = state
            content = ''.join(f'{taxon}\t{new_data[taxon]}\n' for taxon in sorted(new_data))
            assert_same_file(folder / 'trait_data.txt', content)
            if (folder / 'tree.nexus').exists():
                if sha(folder / 'tree.nexus') != sha(tree):
                    raise RuntimeError(f'Changed tree in {folder}; use a new results directory')
            else:
                shutil.copyfile(tree, folder / 'tree.nexus')
            seed = 41400000 + replicate  # identical seeds across coding conditions
            cmd = '\n'.join([
                '1', '1', f'Seed {seed}', *tags,
                f'MLTries {args.ml_tries}', 'MLMaxEval 20000',
                'MLTol 0.000001', 'Run', '',
            ])
            assert_same_file(folder / 'commands.txt', cmd)
            manifest_hashes.append({'scenario': scenario, 'run': replicate,
                                    'coded_state': state, 'data_sha256': sha(folder / 'trait_data.txt'),
                                    'seed': seed})
    save_table(results / 'input_variants.tsv', manifest_hashes)
    print(f'Prepared {3 * args.runs} ML runs; focal nodes: {focal}', flush=True)
    return results, lookup, focal


def exe_path(exe: str) -> str:
    path = Path(exe).expanduser()
    if '/' in exe or path.is_file():
        path = path.resolve()
        if not path.is_file() or not os.access(path, os.X_OK):
            raise RuntimeError(f'Not an executable: {path}')
        return str(path)
    found = shutil.which(exe)
    if not found:
        raise FileNotFoundError(f'Cannot find BayesTraits executable: {exe}')
    return str(Path(found).resolve())


def validate_ml_log(log: Path, nodes: list[str]):
    data = core.ml_parse(log)
    if 'Lh' not in data or not math.isfinite(float(data['Lh'])):
        raise ValueError(f'Invalid ML log likelihood: {log}')
    if not {'qSC', 'qCS'} <= set(data):
        raise ValueError(f'Missing expected rate qSC/qCS in {log}: {list(data)[:20]}')
    for rate in ('qSC', 'qCS'):
        if not math.isfinite(float(data[rate])) or data[rate] < 0:
            raise ValueError(f'Invalid {rate}: {log}')
    nodecols = {name for name in data if NODE_COLUMN.match(name)}
    required = {f'{node} P({state})' for node in nodes for state in ('S','C')}
    if nodecols != required:
        raise ValueError(f'Node columns incorrect in {log}: missing={sorted(required-nodecols)} extra={sorted(nodecols-required)}')
    for node in nodes:
        s, c = float(data[f'{node} P(S)']), float(data[f'{node} P(C)'])
        if not (-1e-4 <= s <= 1.0001 and -1e-4 <= c <= 1.0001 and abs(s+c-1) < 0.0002):
            raise ValueError(f'Invalid probability at {node}: P(S)={s}, P(C)={c}; log={log}')
    return data


def run_jobs(args, results, lookup):
    binary = exe_path(args.exe)
    nodes = [r['node_id'] for r in lookup]
    for scenario in SCENARIOS:
        for i in range(1, args.runs+1):
            folder = results / 'ML' / scenario / f'run{i:02d}'
            log = folder / LOG
            marker = folder / 'complete.ok'
            if marker.exists():
                validate_ml_log(log, nodes)
                print(f'SKIP {scenario} run{i:02d}', flush=True)
                continue
            if log.exists() or (folder / 'stdout.txt').exists():
                raise RuntimeError(f'Partial result at {folder}. Inspect or remove this individual job folder before rerunning.')
            print(f'RUN  {scenario} run{i:02d}', flush=True)
            with (folder / 'commands.txt').open('rb') as inp, (folder / 'stdout.txt').open('wb') as out, (folder / 'stderr.txt').open('wb') as err:
                proc = subprocess.run([binary, 'tree.nexus', 'trait_data.txt'],
                                      cwd=folder, stdin=inp, stdout=out, stderr=err, check=False)
            if proc.returncode != 0:
                raise RuntimeError(f'BayesTraits failed for {folder}, exit={proc.returncode}. See stderr.txt')
            validate_ml_log(log, nodes)
            marker.write_text('SUCCESS\n', encoding='utf-8')


def state_label(prob_c: float) -> str:
    if abs(prob_c - 0.5) <= 0.000001:
        return 'TIE'
    return 'C' if prob_c > 0.5 else 'S'


def analyze(args, results, lookup, focal):
    ids = [r['node_id'] for r in lookup]
    lookup_by_node = {row['node_id']: row for row in lookup}
    parents = node_parents(lookup)
    summaries, audit, picked = [], [], {}
    for scenario in SCENARIOS:
        parsed = []
        for i in range(1, args.runs + 1):
            file = results / 'ML' / scenario / f'run{i:02d}' / LOG
            data = validate_ml_log(file, ids)
            parsed.append((i, data))
            audit.append({'scenario': scenario, 'run': i,
                          'log_likelihood': f'{data["Lh"]:.9f}',
                          'qSC': f'{data["qSC"]:.9f}', 'qCS': f'{data["qCS"]:.9f}'})
        best_i, best = max(parsed, key=lambda pair: pair[1]['Lh'])
        picked[scenario] = best
        likelihoods = [v['Lh'] for _, v in parsed]
        max_node_run_delta = max(max(v[f'{n} P(C)'] for _, v in parsed) -
                                 min(v[f'{n} P(C)'] for _, v in parsed) for n in ids)
        summaries.append({'scenario': scenario, 'syncarpa_code': SCENARIOS[scenario],
                          'best_run': best_i, 'best_log_likelihood': f'{best["Lh"]:.9f}',
                          'qSC': f'{best["qSC"]:.9f}', 'qCS': f'{best["qCS"]:.9f}',
                          'across_run_logL_range': f'{max(likelihoods)-min(likelihoods):.9f}',
                          'across_run_max_node_P_C_range': f'{max_node_run_delta:.9f}',
                          'warning': 'ML_OPTIMA_DIFFER' if max(likelihoods)-min(likelihoods) > 1e-5 or max_node_run_delta > 1e-4 else ''})
    save_table(results / 'ml_run_audit.tsv', audit)
    save_table(results / 'ml_parameter_summary.tsv', summaries)
    long, wide = [], []
    for node in ids:
        row = lookup_by_node[node]
        record = {'node_id': node, 'focal_role': focal.get(node,''),
                  'parent_node_id': parents[node] or '',
                  'n_descendant_tips': row['n_descendant_tips'],
                  'descendant_tips': row['all_descendant_tips']}
        for scenario, best in picked.items():
            s, c = best[f'{node} P(S)'], best[f'{node} P(C)']
            record[f'P_C_{scenario}'] = c
            record[f'P_S_{scenario}'] = s
            record[f'MAP_state_{scenario}'] = state_label(c)
            long.append({'node_id': node, 'focal_role': focal.get(node,''),
                         'scenario': scenario, 'syncarpa_code': SCENARIOS[scenario],
                         'P_colonial': f'{c:.9f}', 'P_solitary': f'{s:.9f}',
                         'MAP_state': state_label(c)})
        for scen in ('unknown','solitary'):
            delta = record[f'P_C_{scen}']-record['P_C_colonial']
            record[f'delta_P_C_{scen}_minus_colonial'] = delta
            record[f'abs_delta_P_C_{scen}_minus_colonial'] = abs(delta)
            record[f'MAP_changed_{scen}'] = int(record[f'MAP_state_{scen}'] != record['MAP_state_colonial'])
        wide.append(record)
    numeric = [*wide[0].keys()]
    wide_strings = []
    for row in wide:
        wide_strings.append({k: f'{v:.9f}' if isinstance(v, float) else v for k, v in row.items()})
    save_table(results / 'all_node_probabilities_long.tsv', long)
    save_table(results / 'all_node_comparison.tsv', wide_strings, numeric)
    save_table(results / 'focal_node_comparison.tsv',
               [r for r in wide_strings if r['node_id'] in focal], numeric)
    summaries_delta = []
    for scen in ('unknown','solitary'):
        vals = [r[f'abs_delta_P_C_{scen}_minus_colonial'] for r in wide]
        ix = max(range(len(vals)),key=vals.__getitem__)
        summaries_delta.append({
            'alternative': scen, 'change_to': SCENARIOS[scen],
            'mean_absolute_delta_P_C': f'{sum(vals)/len(vals):.9f}',
            'max_absolute_delta_P_C': f'{vals[ix]:.9f}',
            'node_of_max_change': wide[ix]['node_id'],
            'nodes_abs_delta_above_0.05': sum(v>0.05 for v in vals),
            'nodes_changed_MAP_state': sum(r[f'MAP_changed_{scen}'] for r in wide),
            'N19_P_C': f'{next(r for r in wide if r["node_id"] == "N19")[f"P_C_{scen}"]:.9f}' if 'N19' in ids else '',
            'N20_P_C': f'{next(r for r in wide if r["node_id"] == "N20")[f"P_C_{scen}"]:.9f}' if 'N20' in ids else '',
        })
    save_table(results / 'overall_change_summary.tsv', summaries_delta)
    print('Best-run ML parameters:')
    for r in summaries:
        print(f"  {r['scenario']:8s} logL={r['best_log_likelihood']} qSC={r['qSC']} qCS={r['qCS']} {r['warning']}")
    print('Focal nodes (P(colonial)):')
    for r in wide:
        if r['node_id'] in focal:
            print(f"  {r['node_id']}: {focal[r['node_id']]}: " +
                  ', '.join(f'{s}={r[f"P_C_{s}"]:.5f}' for s in SCENARIOS))
    print('Output:', results)
    if any(r['warning'] for r in summaries):
        print('WARNING: One or more coding conditions had differing ML optima; inspect ml_run_audit.tsv.', file=sys.stderr)
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--tree', type=Path, default=Path('inputs/tree.nexus'))
    p.add_argument('--data', type=Path, default=Path('inputs/coloniality/trait_data.txt'))
    p.add_argument('--results-dir', type=Path, default=Path('results_syncarpa_ml_sensitivity'))
    p.add_argument('--exe', default='./BayesTraitsV4')
    p.add_argument('--stage', choices=('all', 'prepare', 'run', 'analyze'), default='all')
    p.add_argument('--expected-tips', type=int, default=42)
    p.add_argument('--runs', type=int, default=5)
    p.add_argument('--ml-tries', type=int, default=200)
    args = p.parse_args()
    if not 1 <= args.runs <= 100 or not 1 <= args.ml_tries <= 100000:
        p.error('Require 1 <= --runs <= 100 and 1 <= --ml-tries <= 100000')
    results, lookup, focal = prepare(args)
    if args.stage == 'prepare':
        return
    if args.stage in ('all','run'):
        run_jobs(args,results,lookup)
    if args.stage in ('all','analyze'):
        analyze(args,results,lookup,focal)


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        sys.exit(1)

#!/usr/bin/env python3
"""Run phytools ASR and joint probabilities for all consecutive internal-node paths.
Requires Python 3.10+ (standard library), Rscript, and the two companion R scripts.
"""
import argparse
import csv
import json
import re
import subprocess
from pathlib import Path

BASE = Path(__file__).resolve().parent

def read_csv(path):
    with path.open(newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))

def generate_targets(rows, traits, length):
    """Recover direct internal-parent links from nested descendant-tip sets."""
    by_trait = {t: {} for t in traits}
    for row in rows:
        t = row['trait']
        if t not in by_trait:
            continue
        n = row['node_id']
        tips = frozenset(row['all_descendant_tips'].split(','))
        if n in by_trait[t] or not tips or '' in tips:
            raise ValueError(f'Invalid or duplicate node: {t}/{n}')
        by_trait[t][n] = (tips, row['joint_state'])
    reference = None
    targets = []
    for t, data in by_trait.items():
        if not data:
            raise ValueError(f'No ASR results for {t}')
        sets = {n: v[0] for n, v in data.items()}
        if reference is None:
            reference = sets
        elif sets != reference:
            raise ValueError(f'Node mapping differs for {t}')
        if len(set(sets.values())) != len(sets):
            raise ValueError('Duplicated descendant sets')
        roots = [n for n,s in sets.items() if not any(s < x for x in sets.values())]
        if len(roots) != 1 or len(sets) != len(sets[roots[0]])-1:
            raise ValueError('Expected a complete rooted binary tree')
        parents = {}
        for n,s in sets.items():
            supers = [p for p,x in sets.items() if s < x]
            if supers:
                p = min(supers, key=lambda p: len(sets[p]))
                if any(not sets[p] <= sets[q] for q in supers):
                    raise ValueError(f'Non-nested ancestor sets at {n}')
                parents[n] = p
            for x in sets.values():
                if s & x and not (s <= x or x <= s):
                    raise ValueError('Overlapping non-nested descendant sets')
        for end in sorted(data, key=lambda n: int(n[1:])):
            path = [end]
            while len(path) < length and path[-1] in parents:
                path.append(parents[path[-1]])
            if len(path) == length:
                path.reverse()
                targets.append({'trait': t, 'nodes': ','.join(path),
                                'states': ','.join(data[n][1] for n in path)})
    if not targets:
        raise ValueError(f'No paths with {length} consecutive internal nodes')
    return targets

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', type=Path, default=BASE/'input')
    p.add_argument('--results-dir', type=Path, default=BASE/'output')
    p.add_argument('--config', type=Path, default=BASE/'config.json')
    p.add_argument('--outdir', type=Path)
    p.add_argument('--traits', nargs='+', help='Subset of configured trait identifiers')
    p.add_argument('--path-length', type=int, default=4)
    p.add_argument('--rscript', default='Rscript')
    p.add_argument('--probabilities-only', action='store_true', help='Reuse existing phytools output')
    a = p.parse_args()
    if a.path_length < 2: p.error('--path-length must be >= 2')
    inputs, results, config = (x.expanduser().resolve() for x in (a.inputs,a.results_dir,a.config))
    out = a.outdir.expanduser().resolve() if a.outdir else results/'phytools'
    cfg = json.loads(config.read_text(encoding='utf-8-sig'))['traits']
    traits = list(cfg) if a.traits is None else list(dict.fromkeys(a.traits))
    if not traits or any(t not in cfg or not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*', t) for t in traits):
        p.error('Invalid trait selection')
    if not a.probabilities_only:
        subprocess.run([a.rscript, str(BASE/'joint_ASR.R'), '--inputs', str(inputs),
                        '--results-dir', str(results), '--config', str(config),
                        '--outdir', str(out), '--traits', ','.join(traits)], check=True)
    rows = read_csv(out/'marginal_joint_ML_all_traits.csv')
    targets = generate_targets(rows, traits, a.path_length)
    target_file = out/'joint_probability_targets.tsv'
    with target_file.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=['trait','nodes','states'], delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(targets)
    print(f'Generated {len(targets)} target paths: {target_file}', flush=True)
    subprocess.run([a.rscript, str(BASE/'joint_state_probability.R'), '--results-dir', str(out),
                    '--targets', str(target_file), '--output', str(out/'joint_state_probabilities.csv')], check=True)
    print(f'Completed: {out}', flush=True)

if __name__ == '__main__':
    main()

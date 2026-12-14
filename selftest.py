#!/usr/bin/env python3
"""Exactness self-test for the minimum vertex cover solver in main.py.

Generates random small graphs, computes the exact minimum vertex cover
size by brute force over all vertex subsets, runs the solver as a
subprocess using the kit's I/O format (a batch file in an input
directory, one answer line per graph in the matching output file, with
MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR pointing at scratch dirs), and
verifies every returned size equals the brute-force optimum.  Since the
solver returns only the size, "valid and optimal" means: the size is
attainable (brute force exhibits a cover of exactly that size) and no
smaller cover exists.

Run from the repository root:  python3 selftest.py
Exits 0 and prints a summary line when everything matches.
"""

import itertools
import os
import random
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))


def brute_force_min_cover(n, edges):
    """Exact minimum vertex cover size by trying subsets smallest-first."""
    unique = {(min(u, v), max(u, v)) for u, v in edges}
    for k in range(n + 1):
        for subset in itertools.combinations(range(n), k):
            chosen = set(subset)
            if all(u in chosen or v in chosen for u, v in unique):
                return k
    return n  # unreachable: the full vertex set always covers


def matching_lower_bound(n, edges):
    """Size of a greedy maximal matching: a lower bound on any cover."""
    used = [False] * n
    bound = 0
    for u, v in edges:
        if not used[u] and not used[v]:
            used[u] = used[v] = True
            bound += 1
    return bound


def format_batch(graphs):
    """Serialise [(n, [(u, v), ...]), ...] in the kit's input format."""
    lines = [str(len(graphs))]
    for n, edges in graphs:
        lines.append(f"{n} {len(edges)}")
        lines.extend(f"{u} {v}" for u, v in edges)
    return "\n".join(lines) + "\n"


def run_solver(graphs):
    """Run main.py on one batch (<= 64 graphs); return list of sizes."""
    payload = format_batch(graphs)
    with tempfile.TemporaryDirectory() as tmp:
        in_dir = os.path.join(tmp, "input")
        out_dir = os.path.join(tmp, "output")
        os.makedirs(in_dir)
        os.makedirs(out_dir)
        with open(os.path.join(in_dir, "selftest.in"), "w") as fh:
            fh.write(payload)
        env = dict(os.environ)
        env["MAKEFUN_INPUT_DIR"] = in_dir
        env["MAKEFUN_OUTPUT_DIR"] = out_dir
        proc = subprocess.run(
            [sys.executable, "main.py"],
            cwd=HERE,
            env=env,
            input=payload,
            capture_output=True,
            text=True,
            timeout=60,
        )
        out_path = os.path.join(out_dir, "selftest.out")
        if os.path.exists(out_path):
            with open(out_path) as fh:
                text = fh.read()
        else:
            # Fall back to whatever .out file appeared, else stdout.
            produced = [f for f in os.listdir(out_dir) if f.endswith(".out")]
            if produced:
                with open(os.path.join(out_dir, produced[0])) as fh:
                    text = fh.read()
            else:
                text = proc.stdout
        if proc.returncode != 0:
            raise RuntimeError(
                f"solver exited {proc.returncode}: {proc.stderr.strip()[:500]}"
            )
    answers = [int(tok) for tok in text.split()]
    if len(answers) != len(graphs):
        raise RuntimeError(
            f"expected {len(graphs)} answers, got {len(answers)}: {text!r}"
        )
    return answers


def check_graphs(graphs, label):
    """Check a list of graphs against brute force, 64 per solver run."""
    checked = 0
    for start in range(0, len(graphs), 64):
        batch = graphs[start:start + 64]
        answers = run_solver(batch)
        for (n, edges), got in zip(batch, answers):
            want = brute_force_min_cover(n, edges)
            if got != want:
                raise AssertionError(
                    f"{label}: n={n} edges={edges} solver={got} optimum={want}"
                )
            if not matching_lower_bound(n, edges) <= got <= n:
                raise AssertionError(
                    f"{label}: size {got} outside sane bounds for n={n}"
                )
            checked += 1
    return checked


def random_graphs(rng, count):
    graphs = []
    for _ in range(count):
        n = rng.randint(1, 16)
        density = rng.choice([0.0, 0.1, 0.25, 0.5, 0.75, 1.0])
        edges = []
        for u in range(n):
            for v in range(u + 1, n):
                if rng.random() < density:
                    edges.append((u, v) if rng.random() < 0.5 else (v, u))
                    # Occasionally list an edge twice, as the brief allows.
                    if rng.random() < 0.1:
                        edges.append((v, u))
        rng.shuffle(edges)
        graphs.append((n, edges))
    return graphs


def path_graph(n):
    return n, [(i, i + 1) for i in range(n - 1)]


def cycle_graph(n):
    return n, [(i, (i + 1) % n) for i in range(n)]


def complete_graph(n):
    return n, [(u, v) for u in range(n) for v in range(u + 1, n)]


def complete_bipartite(a, b):
    return a + b, [(u, a + v) for u in range(a) for v in range(b)]


def star_graph(n):
    return n, [(0, i) for i in range(1, n)]


def disjoint_union(parts):
    """Combine graphs on disjoint vertex sets, relabelling as we go."""
    n_total, edges = 0, []
    for n, part_edges in parts:
        edges.extend((u + n_total, v + n_total) for u, v in part_edges)
        n_total += n
    return n_total, edges


def structured_cases():
    """(graph, known optimum, label) for families with closed forms."""
    cases = []
    for n in (1, 2, 3, 4, 5, 10, 17, 40):
        cases.append((path_graph(n), n // 2, f"path{n}"))
    for n in (3, 4, 5, 6, 9, 16, 39, 40):
        cases.append((cycle_graph(n), (n + 1) // 2, f"cycle{n}"))
    for n in (1, 2, 3, 4, 8, 20, 40):
        cases.append((complete_graph(n), max(n - 1, 0), f"complete{n}"))
    for a, b in ((1, 1), (1, 9), (3, 3), (4, 7), (20, 20)):
        # Koenig: min cover of K(a, b) equals its max matching, min(a, b).
        cases.append((complete_bipartite(a, b), min(a, b), f"K{a},{b}"))
    for n in (2, 5, 40):
        cases.append((star_graph(n), 1, f"star{n}"))
    cases.append(((40, []), 0, "empty40"))
    cases.append(((40, [(7, 23), (23, 7), (7, 23)]), 1, "repeated-edge"))
    union = disjoint_union([cycle_graph(5), cycle_graph(5), complete_graph(4)])
    cases.append((union, 3 + 3 + 3, "2xC5+K4"))
    petersen = (10, [(i, (i + 1) % 5) for i in range(5)]
                + [(i, i + 5) for i in range(5)]
                + [(5 + i, 5 + (i + 2) % 5) for i in range(5)])
    cases.append((petersen, 6, "petersen"))
    return cases


def check_structured():
    cases = structured_cases()
    graphs = [graph for graph, _, _ in cases]
    answers = []
    for start in range(0, len(graphs), 64):
        answers.extend(run_solver(graphs[start:start + 64]))
    for (graph, want, label), got in zip(cases, answers):
        n, edges = graph
        if n <= 16 and brute_force_min_cover(n, edges) != want:
            raise AssertionError(f"{label}: closed form disagrees with brute force")
        if got != want:
            raise AssertionError(f"{label}: solver={got} optimum={want}")
    return len(cases)


def greedy_cover_upper_bound(n, edges):
    """Cover from a maximal matching's endpoints: an upper bound."""
    used = [False] * n
    bound = 0
    for u, v in edges:
        if not used[u] and not used[v]:
            used[u] = used[v] = True
            bound += 2
    return bound


def check_timing(rng):
    """One full-size batch (64 graphs of 40 vertices) inside the cap."""
    import time

    graphs = []
    for _ in range(64):
        density = rng.choice([0.08, 0.15, 0.3, 0.5])
        edges = [(u, v) for u in range(40) for v in range(u + 1, 40)
                 if rng.random() < density]
        graphs.append((40, edges))
    start = time.perf_counter()
    answers = run_solver(graphs)
    elapsed = time.perf_counter() - start
    for (n, edges), got in zip(graphs, answers):
        lo = matching_lower_bound(n, edges)
        hi = greedy_cover_upper_bound(n, edges)
        if not lo <= got <= hi:
            raise AssertionError(f"timing batch: {got} outside [{lo}, {hi}]")
    if elapsed >= 1.9:
        raise AssertionError(f"timing batch took {elapsed:.2f}s, cap is 1.9s")
    return len(graphs), elapsed


def main():
    rng = random.Random(20261214)
    total = check_graphs(random_graphs(rng, 256), "random")
    print(f"selftest: {total} random graphs matched brute-force optimum")
    structured = check_structured()
    print(f"selftest: {structured} structured graphs matched known optima")
    timed, elapsed = check_timing(rng)
    print(f"selftest: {timed} graphs of 40 vertices solved in {elapsed:.2f}s")
    print("selftest OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Checks on a components file (lines "n F R2 R4 M D a", as printed by `rust ... components N`).

Usage:
  python3 checks.py mason COMPONENTS       each of R2, R4, M, D against Mason's symmetry b-files
  python3 checks.py subgroups COMPONENTS   Burnside over each subgroup of D4 (residues must be 0)
  python3 checks.py residues COMPONENTS RESIDUES   F and R2 against `rust ... residues N` output
  python3 checks.py crt COMPONENTS RESIDUES...      combine residue runs by the CRT into exact F, R2, a
  python3 checks.py compare COMPONENTS     a new run against components-46.txt
  python3 checks.py exact COMPONENTS GROUPS  the exact-symmetry sequences A056879 to A056884, A357647
                                            and A357648 from the at-least counts and `rust ... groups N`
  python3 checks.py axis COMPONENTS PARTS CENTERS [--bfile DIR]  A056879 split by where its axis
                                            runs, from `rust ... parts` and `rust ... groups N --centers`
"""
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parent / 'data'
MASON = ['056879', '056880', '056881', '056882', '056883', '357647', '357648']
EXACT = MASON[:5] + ['056884'] + MASON[5:]


def bfile(name):
    with open(name) as f:
        return {int(k): int(v) for k, v in (l.split()[:2] for l in f if l.strip() and not l.startswith('#'))}


def components(name):
    with open(name) as f:
        return {r[0]: r for r in (list(map(int, l.split())) for l in f if l.strip() and not l.startswith('#'))}


def mason(rows):
    """M, D, R2, R4 count copies with each symmetry; Mason's sequences count exact symmetry groups."""
    s = {a: bfile(DATA / f'b{a}.original.txt') for a in MASON}
    g = lambda a, n: s[a].get(n, 0)
    top = min(max(v) for v in s.values())
    bad = []
    for n in range(1, min(top, max(rows)) + 1):
        _, F, R2, R4, M, D, a = rows[n]
        want = dict(M=2 * g('056879', n) + 2 * g('056880', n) + g('357648', n),
                    D=2 * g('056881', n) + 2 * g('056882', n) + g('357648', n),
                    R2=4 * g('056883', n) + 2 * g('056880', n) + 2 * g('056882', n) + 2 * g('357647', n)
                    + g('357648', n),
                    R4=2 * g('357647', n) + g('357648', n))
        bad += [(n, k, v, want[k]) for k, v in dict(M=M, D=D, R2=R2, R4=R4).items() if v != want[k]]
    print(f"R2, R4, M, D vs Mason's b-files, n <= {min(top, max(rows))}:", 'all agree' if not bad else bad)


def subgroups(rows):
    """Orbits of each subgroup must be whole: a wrong term shows as a nonzero residue."""
    print(" n  r180 (2)  axis (2)  diag (2)  C4 (4)  axes (4)  diags (4)  D4 (8)")
    for n in sorted(rows):
        _, F, R2, R4, M, D, _ = rows[n]
        r = [(F + R2) % 2, (F + M) % 2, (F + D) % 2, (F + R2 + 2 * R4) % 4, (F + R2 + 2 * M) % 4,
             (F + R2 + 2 * D) % 4, (F + R2 + 2 * R4 + 2 * M + 2 * D) % 8]
        if n >= 36 or any(r):
            print(f"{n:2d} " + ''.join(f"{x:>9d}" for x in r))


def residues(rows, res_name):
    """The transfer matrix's F and R2 mod 2^16 against the components file."""
    with open(res_name) as f:
        res = {r[0]: r for r in (list(map(int, l.split())) for l in f if l.strip() and not l.startswith('#'))}
    print(" n   F: file mod 2^16  sweep   R2: file mod 2^16  sweep   D4 sum with sweep's F, R2 (mod 8)")
    for n in sorted(set(rows) & set(res)):
        _, F, R2, R4, M, D, _ = rows[n]
        _, f16, r16 = res[n]
        d4 = (f16 + r16 + 2 * R4 + 2 * M + 2 * D) % 8
        if n >= 36 or F % 65536 != f16 or R2 % 65536 != r16 or d4:
            print(f"{n:2d}  {F % 65536:>17d} {f16:>6d}  {R2 % 65536:>17d} {r16:>6d}   {d4}")


def read_residues(name):
    """(modulus, {n: (F mod m, R2 mod m)}) from a residues file with a '# modulus m' line."""
    m, rows = None, {}
    with open(name) as f:
        for line in f:
            if line.startswith('# modulus'):
                m = int(line.split()[2])
            elif line.strip() and not line.startswith('#'):
                n, fr, r2 = map(int, line.split())
                rows[n] = (fr, r2)
    return m, rows


def crt(rows, names):
    """Exact F(n) and R2(n) where the product of the moduli exceeds A001168(n): F(n) counts a
    subset of the fixed polyominoes, and R2(n) <= F(n)."""
    bound = bfile(DATA / 'b001168.original.txt')
    runs = [read_residues(name) for name in names]
    mods = [m for m, _ in runs]
    prod = 1
    for m in mods:
        prod *= m

    def combine(vals):
        x = 0
        for v, m in zip(vals, mods):
            q = prod // m
            x += v * q * pow(q, -1, m)
        return x % prod

    print(f"moduli {mods}, product about 2^{prod.bit_length() - 1}")
    print(" n  F(n) by CRT       b006724.original.ERROR.txt        R2(n) by CRT    search          a(n)")
    for n in sorted(set.intersection(*(set(r) for _, r in runs))):
        if bound[n] >= prod:
            continue
        f = combine([r[n][0] for _, r in runs])
        r2 = combine([r[n][1] for _, r in runs])
        jensen = rows[n][1] if n in rows else None
        if n >= 36:
            _, _, _, R4, M, D, _ = rows[n]
            q, r = divmod(f + r2 + 2 * R4 + 2 * M + 2 * D, 8)
            mark = '' if f == jensen and r2 == rows[n][2] else '   <- differs'
            print(f"{n:2d}  {f:>28d}  {jensen!s:>28}  {r2:>14d} {rows[n][2]:>14d}  "
                  f"{q if r == 0 else 'sum not 0 mod 8'}{mark}")


def compare(rows):
    """A new run against components-46.txt for n <= 46, every column; it agrees with
    components-42.txt for n <= 41 and with the CRT terms at n = 42. Exits 1 on a difference."""
    ref = components(DATA / 'components-46.txt')
    top, known = max(rows), max(ref)
    bad = [n for n in range(min(top, known) + 1) if rows[n] != ref[n]]
    print(f'n <= {min(top, known)} vs components-46.txt:', 'all agree' if not bad else f'DIFFER at {bad}')
    free = bfile(DATA / 'b000105.original.txt')
    for n in range(known + 1, top + 1):
        _, F, R2, R4, M, D, a = rows[n]
        q, r = divmod(F + R2 + 2 * R4 + 2 * M + 2 * D, 8)
        if r or q != a:
            print(f'n = {n}: Burnside sum not a multiple of 8')
            bad.append(n)
        else:
            print(f'new: A000104({n}) = {a}, A001419({n}) = A000105({n}) - A000104({n}) = {free[n] - a}')
    sys.exit(1 if bad else 0)

def exact(rows, groups_name):
    """The free hole-free polyominoes by full symmetry group, from M, D, R2 and R4 and the group
    counts B_ax, B_dg and B_all, each against its b-file where that has the term. Exits 1 on a
    difference or a value that is not whole."""
    groups = components(groups_name)
    have = {a: bfile(DATA / f'b{a}.original.txt') for a in EXACT if (DATA / f'b{a}.original.txt').exists()}
    bad, out = [], {a: {} for a in EXACT}
    for n in sorted(set(rows) & set(groups)):
        if n == 0:
            continue
        _, F, R2, R4, M, D, a = rows[n]
        _, b_ax, b_dg, b_all = groups[n]
        v = {}
        v['357648'] = b_all
        v['056880'], r1 = divmod(b_ax - b_all, 2)
        v['056882'], r2 = divmod(b_dg - b_all, 2)
        v['357647'], r3 = divmod(R4 - b_all, 2)
        v['056879'], r4 = divmod(M - 2 * v['056880'] - b_all, 2)
        v['056881'], r5 = divmod(D - 2 * v['056882'] - b_all, 2)
        v['056883'], r6 = divmod(R2 - 2 * v['056880'] - 2 * v['056882'] - 2 * v['357647'] - b_all, 4)
        v['056884'] = a - sum(v[k] for k in MASON)
        if any((r1, r2, r3, r4, r5, r6)) or min(v.values()) < 0:
            bad.append((n, 'not whole or negative'))
        for k, x in v.items():
            out[k][n] = x
            if k in have and n in have[k] and have[k][n] != x:
                bad.append((n, f'A{k}', x, have[k][n]))
    for k in EXACT:
        known = max(have[k]) if k in have else 0
        new = [n for n in sorted(out[k]) if n > known]
        print(f"A{k}: agrees with its b-file to n = {min(known, max(out[k]))}"
              + (f"; new at n = {new[0]} to {new[-1]}" if new else ''))
    print('all agree' if not bad else f'DIFFER: {bad}')
    return out, bad


AXIS_URL = 'https://github.com/charlesreid1/A000104'
AXIS_FILES = {
    'cells': ('bfile-hole-free-axis-through-cells.txt', 'n cells', 'passes through the centers'
              ' of a row of cells'),
    'between': ('bfile-hole-free-axis-between-cells.txt', '2n cells', 'passes between two rows'
                ' of cells'),
}


def axis(rows, parts_name, centers_name, bfile_dir=None):
    """A056879 split by its axis: through cell centers, (M-cells - B-cell - B-edge)/2, and
    between cells, (M-between - B-vertex - B-edge)/2, with B-edge in one orientation. Checks
    M-cells + M-between = M and that the two halves sum to A056879. Exits 1 on a failure."""
    with open(parts_name) as f:
        lines = f.read().split('# by spine')[0].splitlines()
    parts = {r[0]: r for r in (list(map(int, l.split())) for l in lines if l.strip() and not l.startswith('#'))}
    centers = components(centers_name)
    bad, out = [], {'cells': {}, 'between': {}}
    for n in sorted(set(rows) & set(parts) & set(centers)):
        if n == 0:
            continue
        M = rows[n][4]
        m_cells, m_between = parts[n][6], parts[n][7]
        _, ax_cell, ax_edge, ax_vertex, _, _, all_cell, all_vertex = centers[n]
        b_ax, b_all = ax_cell + 2 * ax_edge + ax_vertex, all_cell + all_vertex
        a879, r0 = divmod(M - 2 * ((b_ax - b_all) // 2) - b_all, 2)
        cells, r1 = divmod(m_cells - ax_cell - ax_edge, 2)
        between, r2 = divmod(m_between - ax_vertex - ax_edge, 2)
        if m_cells + m_between != M or any((r0, r1, r2)) or min(cells, between) < 0 \
                or cells + between != a879 or (n % 2 and between):
            bad.append(n)
        out['cells'][n], out['between'][n] = cells, between
        print(n, cells, between)
    print('all agree' if not bad else f'DIFFER at n = {bad}')
    if bfile_dir and not bad:
        top = max(out['cells'])
        for key, (name, size, where) in AXIS_FILES.items():
            terms = out[key] if key == 'cells' else {k // 2: v for k, v in out[key].items() if k % 2 == 0}
            last = max(terms)
            with open(Path(bfile_dir) / name, 'w') as f:
                f.write(f'# Number of polyominoes without holes with {size} and exactly one line of'
                        f' reflection symmetry, where that line is parallel to the grid and {where},'
                        f' n = 1..{last}, from the n = {top} run of the program at {AXIS_URL}\n')
                f.writelines(f'{k} {terms[k]}\n' for k in range(1, last + 1))
            print(f'wrote {Path(bfile_dir) / name}')
    return bad


if __name__ == '__main__':
    cmd, rows = sys.argv[1], components(sys.argv[2])
    if cmd == 'axis':
        rest = sys.argv[3:]
        out_dir = rest[rest.index('--bfile') + 1] if '--bfile' in rest else None
        sys.exit(1 if axis(rows, rest[0], rest[1], out_dir) else 0)
    {'mason': lambda: mason(rows), 'subgroups': lambda: subgroups(rows),
     'residues': lambda: residues(rows, sys.argv[3]), 'crt': lambda: crt(rows, sys.argv[3:]),
     'compare': lambda: compare(rows),
     'exact': lambda: sys.exit(1 if exact(rows, sys.argv[3])[1] else 0)}[cmd]()

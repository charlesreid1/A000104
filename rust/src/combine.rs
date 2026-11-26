//! A run assembled from its jobs' checkpoint directories: `combine` reads the strip files and
//! unit files of a sweep and a search that ran apart, checks them and prints what `components
//! n --r2 both` prints; `parts` sums a search's unit files by job and run.

use crate::checkpoint::{Saved, strip_name, unit_name};
use crate::ring::Ring;
use crate::search::{self, Symmetric, Unit};
use crate::{Counts, FixedCounts, Modulus, Residues, Terms, WithRing, exact, moduli, terms, tm};
use std::collections::BTreeMap;
use std::path::PathBuf;

/// What a checkpoint directory holds, by the command in its settings file.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Holds {
    pub n: usize,
    /// Strip files, of a sweep with these flags.
    pub sweep: Option<Flags>,
    /// Unit files of `search::units(n, true)`.
    pub search: bool,
}

/// The flags strip files depend on.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Flags {
    pub merge: bool,
    pub counts: Counts,
}

/// What a directory of `command` holds: `strips` and `fixed` and `residues` strip files,
/// `search` unit files, and `components` and `terms` both.
pub fn holds(command: &str) -> Result<Holds, String> {
    let words: Vec<&str> = command.split_whitespace().collect();
    let bad = || format!("not a command of this program: {command}");
    let (&kind, rest) = words.split_first().ok_or_else(bad)?;
    let n = rest.first().and_then(|w| w.parse().ok()).ok_or_else(bad)?;
    let flags = Flags {
        merge: !words.contains(&"--no-merge"),
        counts: if kind == "residues" || words.windows(2).any(|p| p == ["--counts", "16"]) {
            Counts::Bits16
        } else {
            Counts::Bits64
        },
    };
    let (sweep, search) = match kind {
        "strips" | "fixed" | "residues" => (true, false),
        "search" => (false, true),
        "components" | "terms" => (true, true),
        _ => return Err(bad()),
    };
    Ok(Holds {
        n,
        sweep: sweep.then_some(flags),
        search,
    })
}

/// A directory opened for `combine` or `parts`, with what it holds.
struct Dir {
    saved: Saved,
    holds: Holds,
}

/// Opens each directory and checks that they are of one run: the same n and commit, and the
/// same flags for every directory with strip files.
fn open_all(n: Option<usize>, paths: &[PathBuf]) -> Result<Vec<Dir>, String> {
    let mut dirs: Vec<Dir> = Vec::new();
    for path in paths {
        let saved = Saved::open(path)?;
        let holds = holds(&saved.command).map_err(|e| format!("{}: {e}", path.display()))?;
        let first = dirs.first();
        let want_n = n.or(first.map(|d| d.holds.n));
        if let Some(want) = want_n
            && holds.n != want
        {
            return Err(format!(
                "{} holds a run to n = {} ({}), not to {want}",
                path.display(),
                holds.n,
                saved.command
            ));
        }
        if let Some(d) = first
            && saved.commit != d.saved.commit
        {
            return Err(format!(
                "{} is of commit {}, and {} of commit {}; a run's jobs build one commit",
                path.display(),
                saved.commit,
                d.saved.dir.display(),
                d.saved.commit
            ));
        }
        let other = dirs.iter().find_map(|d| {
            d.holds
                .sweep
                .zip(holds.sweep)
                .filter(|(a, b)| a != b)
                .map(|_| d)
        });
        if let Some(d) = other {
            return Err(format!(
                "{} ({}) and {} ({}) hold sweeps with other flags",
                path.display(),
                saved.command,
                d.saved.dir.display(),
                d.saved.command
            ));
        }
        dirs.push(Dir { saved, holds });
    }
    Ok(dirs)
}

/// The one copy of a file among the directories: the first one found, which every other copy
/// must match byte for byte.
fn one_copy<T>(
    name: &str,
    found: impl Iterator<Item = Result<Option<(T, Vec<u8>, PathBuf)>, String>>,
) -> Result<Option<T>, String> {
    let mut first: Option<(T, Vec<u8>, PathBuf)> = None;
    for f in found {
        let Some((value, bytes, dir)) = f? else {
            continue;
        };
        match &first {
            Some((_, b, d)) if *b != bytes => {
                return Err(format!(
                    "{name} differs between {} and {}",
                    d.display(),
                    dir.display()
                ));
            }
            Some(_) => {}
            None => first = Some((value, bytes, dir)),
        }
    }
    Ok(first.map(|(v, ..)| v))
}

/// The sweep mod one modulus from the strip files in `dirs`.
struct ReadSweep<'a> {
    dirs: &'a [&'a Saved],
    n: usize,
    merge: bool,
}

impl WithRing for ReadSweep<'_> {
    type Out = Result<Residues, String>;

    fn run<R: Ring>(self, m: Modulus) -> Self::Out {
        let mut strips = Vec::new();
        for w in 1..=self.n.div_ceil(2) {
            let name = strip_name::<R>(w);
            let found = self.dirs.iter().map(|d| {
                Ok(d.strip::<R>(w, self.n, self.merge)?
                    .map(|(s, b)| (s, b, d.dir.clone())))
            });
            strips.push(one_copy(&name, found)?.ok_or(format!(
                "strip {w} {} is in none of the directories (no {name})",
                m.label()
            ))?);
        }
        Ok(Residues::of(&tm::combine_strips(self.n, &strips)))
    }
}

/// Every unit of `units` from the unit files in `dirs`, or the first one missing.
fn read_units(
    dirs: &[&Saved],
    n: usize,
    units: &[Unit],
) -> Result<Vec<(Unit, Vec<u64>)>, String> {
    units
        .iter()
        .map(|u| {
            let name = unit_name(u);
            let found = dirs
                .iter()
                .map(|d| Ok(d.unit(n, u)?.map(|(c, b)| (c, b, d.dir.clone()))));
            let counts = one_copy(&name, found)?.ok_or(format!(
                "unit {name} of {} is in none of the directories",
                units.len()
            ))?;
            Ok((*u, counts))
        })
        .collect()
}

/// A run assembled by `combine`, with its checks.
pub struct Combined {
    pub terms: Terms,
    pub fixed: FixedCounts,
    pub sym: Symmetric,
    /// One line per check, for stderr.
    pub report: Vec<String>,
    /// Whether every check passed.
    pub ok: bool,
}

/// Reads every strip file and unit file of a run to n from `paths`, checks them and assembles
/// a(n) as `components n --r2 both` does. Refuses directories of other runs, and missing,
/// damaged or conflicting files, naming them.
pub fn combine(n: usize, paths: &[PathBuf]) -> Result<Combined, String> {
    let dirs = open_all(Some(n), paths)?;
    let sweeps: Vec<&Saved> = dirs
        .iter()
        .filter(|d| d.holds.sweep.is_some())
        .map(|d| &d.saved)
        .collect();
    let searches: Vec<&Saved> = dirs
        .iter()
        .filter(|d| d.holds.search)
        .map(|d| &d.saved)
        .collect();
    let Some(flags) = dirs.iter().find_map(|d| d.holds.sweep) else {
        return Err("no directory holds strip files (strips, fixed or components)".into());
    };
    if searches.is_empty() {
        return Err("no directory holds unit files (search or components)".into());
    }
    let mut report = vec![format!(
        "# combine {n}: commit {}, strips from {}, units from {}",
        dirs[0].saved.commit,
        names(&sweeps),
        names(&searches)
    )];
    let runs = moduli(n, flags.counts)
        .into_iter()
        .map(|m| {
            let job = ReadSweep {
                dirs: &sweeps,
                n,
                merge: flags.merge,
            };
            Ok((m, crate::with_ring(m, job)?))
        })
        .collect::<Result<Vec<_>, String>>()?;
    let fixed = exact(n, &runs);
    let units = search::units(n, true);
    let sym = search::assemble(n, read_units(&searches, n, &units)?);
    report.push(format!(
        "# read {} strip files ({}) and {} unit files",
        runs.len() * n.div_ceil(2),
        runs.iter()
            .map(|(m, _)| m.name())
            .collect::<Vec<_>>()
            .join(", "),
        units.len()
    ));

    let mut ok = true;
    let r2_bad = r2_by_center(&fixed, &sym);
    report.push(format!(
        "# R2 by center, transfer matrix vs search: {}",
        if r2_bad.is_empty() {
            "agree".into()
        } else {
            format!("DIFFER at {}", r2_bad.join(", "))
        }
    ));
    ok &= r2_bad.is_empty();
    let out = terms(n, &fixed.f, Some(&fixed.r2()), &sym);
    if !out.bad.is_empty() {
        report.push(format!(
            "# Burnside sum not a multiple of 8 at n = {:?}; a(n) printed as 0 there",
            out.bad
        ));
        ok = false;
    }
    let sub_bad = subgroups(&out);
    report.push(format!(
        "# subgroup sums: {}",
        if sub_bad.is_empty() {
            "whole".into()
        } else {
            format!("NOT WHOLE at {}", sub_bad.join(", "))
        }
    ));
    ok &= sub_bad.is_empty();
    Ok(Combined {
        terms: out,
        fixed,
        sym,
        report,
        ok,
    })
}

fn names(dirs: &[&Saved]) -> String {
    let all: Vec<String> = dirs.iter().map(|d| d.dir.display().to_string()).collect();
    all.join(", ")
}

/// Where the sweep's R2 by center differs from the search's: cell centers and vertices each,
/// and the sweep's two edge kinds against both orientations of the search's edge midpoints.
fn r2_by_center(fixed: &FixedCounts, sym: &Symmetric) -> Vec<String> {
    let (tm, s) = (&fixed.r2_parts, &sym.r2_parts);
    let mut bad = Vec::new();
    for w in 1..fixed.f.len() {
        let pairs = [
            ("cell center", tm[0][w], s[0][w] as u128),
            ("edge midpoint", tm[1][w] + tm[3][w], 2 * s[1][w] as u128),
            ("vertex", tm[2][w], s[2][w] as u128),
        ];
        for (kind, a, b) in pairs {
            if a != b {
                bad.push(format!("n = {w} ({kind})"));
            }
        }
    }
    bad
}

/// Where Burnside's sum over a subgroup of the square's symmetries is not whole, as in
/// `checks.py subgroups`: the half-turn, an axis mirror, a diagonal mirror, the quarter-turns,
/// both axis mirrors, both diagonal mirrors, and all eight.
fn subgroups(t: &Terms) -> Vec<String> {
    let mut bad = Vec::new();
    for w in 1..t.f.len() {
        let (f, r2, r4, m, d) = (t.f[w], t.r2[w], t.r4[w], t.m[w], t.d[w]);
        let sums = [
            ("half-turn", (f + r2) % 2),
            ("axis mirror", (f + m) % 2),
            ("diagonal mirror", (f + d) % 2),
            ("quarter-turns", (f + r2 + 2 * r4) % 4),
            ("axis mirrors", (f + r2 + 2 * m) % 4),
            ("diagonal mirrors", (f + r2 + 2 * d) % 4),
            ("all eight", (f + r2 + 2 * r4 + 2 * m + 2 * d) % 8),
        ];
        for (group, r) in sums {
            if r != 0 {
                bad.push(format!("n = {w} ({group})"));
            }
        }
    }
    bad
}

/// A search's counts by job and run, summed over the units in one run's directories.
pub struct Parts {
    pub n: usize,
    /// `runs[(job, run)][w]`.
    pub runs: BTreeMap<(usize, usize), Vec<u64>>,
    pub units: usize,
}

/// Sums the unit files in `paths` by job and run. Every unit of `search::units(n, true)` must
/// be there once, as for `combine`.
pub fn parts(paths: &[PathBuf]) -> Result<Parts, String> {
    let dirs = open_all(None, paths)?;
    if let Some(d) = dirs.iter().find(|d| !d.holds.search) {
        return Err(format!(
            "{} holds no unit files ({})",
            d.saved.dir.display(),
            d.saved.command
        ));
    }
    let n = dirs[0].holds.n;
    let searches: Vec<&Saved> = dirs.iter().map(|d| &d.saved).collect();
    let units = search::units(n, true);
    let mut runs: BTreeMap<(usize, usize), Vec<u64>> = BTreeMap::new();
    for (u, counts) in read_units(&searches, n, &units)? {
        let sum = runs.entry((u.job, u.run)).or_insert_with(|| vec![0; n + 1]);
        for (t, c) in sum.iter_mut().zip(counts) {
            *t += c;
        }
    }
    Ok(Parts {
        n,
        runs,
        units: units.len(),
    })
}

impl Parts {
    /// Job j's counts by size, over all its runs.
    pub fn job(&self, j: usize) -> Vec<u64> {
        let mut sum = vec![0; self.n + 1];
        for ((job, _), counts) in &self.runs {
            if *job == j {
                sum.iter_mut().zip(counts).for_each(|(t, c)| *t += c);
            }
        }
        sum
    }
}

//! Free polyominoes without holes (OEIS A000104), by Burnside's lemma over the 8 symmetries of
//! the square:
//!
//! 8 a(n) = F(n) + R2(n) + 2 R4(n) + 2 M(n) + 2 D(n),
//!
//! where F counts fixed hole-free n-ominoes (A006724) and R2, R4, M, D the fixed ones with a
//! 180-degree, 90-degree, vertical-mirror and diagonal-mirror symmetry. See `../a000104.md`.

pub mod bfile;
pub mod brute;
pub mod checkpoint;
pub mod combine;
pub mod ring;
pub mod search;
pub mod spill;
pub mod tm;

use checkpoint::Checkpoint;
use ring::{MODULI_16, Mod61, Ring, WithRing16, Wrap64, crt, crt_many, moduli_16, with_ring_16};
use std::collections::BTreeMap;

/// Largest n the transfer matrix supports (strips of up to `tm::MAX_STRIP` rows).
pub const MAX_N: usize = 2 * tm::MAX_STRIP;

/// Exact F(n) and R2(n) for n <= N from the transfer matrix.
pub struct FixedCounts {
    pub f: Vec<u128>,
    /// R2 by center: cell, horizontal-edge midpoint, vertex, vertical-edge midpoint.
    pub r2_parts: [Vec<u128>; 4],
    pub steps: u64,
    pub peak: usize,
}

impl FixedCounts {
    pub fn r2(&self) -> Vec<u128> {
        (0..self.f.len())
            .map(|w| self.r2_parts.iter().map(|p| p[w]).sum())
            .collect()
    }
}

/// The counts the sweep keeps per state: 64-bit, in one run modulo 2^64 and one modulo
/// 2^61 - 1; or 16-bit, in one run per 16-bit modulus, with a third of the memory a state.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Counts {
    Bits64,
    Bits16,
}

/// Whether the counts to n can pass 2^64 (F(n) < 4^n), so a second sweep runs modulo 2^61 - 1.
fn needs_mod61(n: usize) -> bool {
    n > 31
}

/// The modulus of one sweep: 2^64, 2^61 - 1, or one of the 16-bit moduli.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Modulus {
    M64,
    M61,
    M16(u32),
}

impl Modulus {
    /// "2^64", "2^61-1" or a 16-bit modulus, as file names and `--modulus` give it.
    pub fn parse(s: &str) -> Option<Modulus> {
        match s {
            "2^64" => Some(Modulus::M64),
            "2^61-1" => Some(Modulus::M61),
            _ => s
                .parse()
                .ok()
                .filter(|m| MODULI_16.contains(m))
                .map(Modulus::M16),
        }
    }

    pub fn name(self) -> String {
        match self {
            Modulus::M64 => "2^64".into(),
            Modulus::M61 => "2^61-1".into(),
            Modulus::M16(m) => m.to_string(),
        }
    }

    /// "mod 2^64", "mod 2^61 - 1" or "mod 65521", for progress lines.
    pub fn label(self) -> String {
        match self {
            Modulus::M61 => "mod 2^61 - 1".into(),
            m => format!("mod {}", m.name()),
        }
    }
}

/// The sweeps `counts` takes for n, in the order they run.
pub fn moduli(n: usize, counts: Counts) -> Vec<Modulus> {
    match counts {
        Counts::Bits64 if needs_mod61(n) => vec![Modulus::M64, Modulus::M61],
        Counts::Bits64 => vec![Modulus::M64],
        Counts::Bits16 => moduli_16(n).iter().map(|&m| Modulus::M16(m)).collect(),
    }
}

/// Something to run with the ring of a modulus.
pub trait WithRing {
    type Out;
    fn run<R: Ring>(self, m: Modulus) -> Self::Out;
}

/// Runs `job` with the ring of `m`.
pub fn with_ring<J: WithRing>(m: Modulus, job: J) -> J::Out {
    struct Sixteen<J>(J, Modulus);
    impl<J: WithRing> WithRing16 for Sixteen<J> {
        type Out = J::Out;
        fn run<R: Ring>(self, _: u32) -> J::Out {
            self.0.run::<R>(self.1)
        }
    }
    match m {
        Modulus::M64 => job.run::<Wrap64>(m),
        Modulus::M61 => job.run::<Mod61>(m),
        Modulus::M16(x) => with_ring_16(x, Sixteen(job, m)).expect("a 16-bit modulus"),
    }
}

/// Runs the transfer matrix in the runs `counts` takes for n and combines them by the CRT.
/// Strips finished in `checkpoint` are read, not run.
pub fn fixed_counts(
    n: usize,
    merge: bool,
    counts: Counts,
    limit: Option<&tm::Limit>,
    checkpoint: Option<&Checkpoint>,
) -> FixedCounts {
    assert!(n <= MAX_N, "n = {n} is past the largest supported, {MAX_N}");
    struct Sweep<'a> {
        n: usize,
        merge: bool,
        limit: Option<&'a tm::Limit<'a>>,
        checkpoint: Option<&'a Checkpoint>,
    }
    impl WithRing for Sweep<'_> {
        type Out = Residues;
        fn run<R: Ring>(self, m: Modulus) -> Residues {
            let fx = tm::fixed_with::<R>(
                self.n,
                self.merge,
                self.limit,
                self.checkpoint,
                progress(&m.label()),
            );
            Residues::of(&fx)
        }
    }
    let runs: Vec<(Modulus, Residues)> = moduli(n, counts)
        .into_iter()
        .map(|m| {
            let job = Sweep {
                n,
                merge,
                limit,
                checkpoint,
            };
            (m, with_ring(m, job))
        })
        .collect();
    exact(n, &runs)
}

/// One sweep's F and R2 by center, as residues.
pub struct Residues {
    f: Vec<u64>,
    r2: [Vec<u64>; 4],
    steps: u64,
    peak: usize,
}

impl Residues {
    pub fn of<R: Ring>(fx: &tm::Fixed<R>) -> Residues {
        let res = |v: &[R]| v.iter().map(|x| x.residue()).collect();
        Residues {
            f: res(&fx.f),
            r2: std::array::from_fn(|i| res(&fx.r2[i])),
            steps: fx.steps,
            peak: fx.peak,
        }
    }
}

/// Exact F and R2 by center from the sweeps of `moduli(n, counts)`, by the CRT.
pub fn exact(n: usize, runs: &[(Modulus, Residues)]) -> FixedCounts {
    let value = |pick: &dyn Fn(&Residues) -> &[u64], w: usize| -> u128 {
        match runs {
            [(Modulus::M64, a)] => pick(a)[w] as u128,
            [(Modulus::M64, a), (Modulus::M61, b)] => crt(pick(a)[w], pick(b)[w]),
            _ => crt_many(
                &runs
                    .iter()
                    .map(|(m, r)| match m {
                        Modulus::M16(x) => (*x as u64, pick(r)[w]),
                        _ => panic!("16-bit moduli only past one sweep mod 2^64"),
                    })
                    .collect::<Vec<_>>(),
            ),
        }
    };
    let all = |pick: &dyn Fn(&Residues) -> &[u64]| (0..=n).map(|w| value(pick, w)).collect();
    FixedCounts {
        f: all(&|r| &r.f),
        r2_parts: std::array::from_fn(|i| all(&|r| &r.r2[i])),
        steps: runs[0].1.steps,
        peak: runs[0].1.peak,
    }
}

/// What `checkpoint` holds of `fixed_counts`'s sweeps, for the "# resuming" line.
pub fn resume_summary(checkpoint: &Checkpoint, n: usize, counts: Counts) -> String {
    describe_sweeps(checkpoint, n, &moduli(n, counts))
}

/// What `checkpoint` holds of the sweeps to n in `moduli`, for the "# resuming" line.
pub fn describe_sweeps(checkpoint: &Checkpoint, n: usize, moduli: &[Modulus]) -> String {
    struct Describe<'a>(&'a Checkpoint, usize);
    impl WithRing for Describe<'_> {
        type Out = String;
        fn run<R: Ring>(self, m: Modulus) -> String {
            self.0.describe::<R>(&m.label(), self.1)
        }
    }
    let parts = moduli.iter().map(|&m| with_ring(m, Describe(checkpoint, n)));
    parts.collect::<Vec<_>>().join("; ")
}

/// A stderr line per finished strip: its height, state-steps, peak states and elapsed time,
/// and for a strip that spilled, its columns on disk, bytes written, peak bytes on disk and
/// window halvings.
pub fn progress<R>(label: &str) -> impl Fn(usize, &tm::Strip<R>) + use<R> {
    let (start, label) = (std::time::Instant::now(), label.to_string());
    move |w, s| {
        let d = &s.disk;
        let disk = if d.columns > 0 {
            format!(
                "; on disk {} columns, {:.2} GB written, peak {:.2} GB, {} halvings",
                d.columns,
                d.written as f64 / 1e9,
                d.peak as f64 / 1e9,
                d.halvings
            )
        } else {
            String::new()
        };
        eprintln!(
            "# {label}: strip {w} done, {} state-steps, peak {} states, {:.1}s{disk}",
            s.steps,
            s.peak,
            start.elapsed().as_secs_f64()
        )
    }
}

/// a(n) and its five Burnside terms, for n <= N.
pub struct Terms {
    pub a: Vec<u128>,
    pub f: Vec<u128>,
    pub r2: Vec<u128>,
    pub r4: Vec<u128>,
    pub m: Vec<u128>,
    pub d: Vec<u128>,
    /// Sizes whose Burnside sum is not a multiple of 8 (a wrong input); their a(n) is 0.
    pub bad: Vec<usize>,
}

/// Assembles a(n), n <= N. F comes from `f`; R2 from `r2` if given, else from the search.
pub fn terms(n: usize, f: &[u128], r2: Option<&[u128]>, sym: &search::Symmetric) -> Terms {
    let r2: Vec<u128> = match r2 {
        Some(v) => v.to_vec(),
        None => sym.r2.iter().map(|&x| x as u128).collect(),
    };
    let wide = |v: &[u64]| v.iter().map(|&x| x as u128).collect::<Vec<_>>();
    let (r4, m, d) = (wide(&sym.r4), wide(&sym.m), wide(&sym.d));
    let (mut a, mut bad) = (vec![1u128], Vec::new());
    for w in 1..=n {
        let total = f[w] + r2[w] + 2 * r4[w] + 2 * m[w] + 2 * d[w];
        if !total.is_multiple_of(8) {
            bad.push(w);
        }
        a.push(if total.is_multiple_of(8) {
            total / 8
        } else {
            0
        });
    }
    Terms {
        a,
        f: f[..=n].to_vec(),
        r2,
        r4,
        m,
        d,
        bad,
    }
}

/// F(0..=n) from a b-file of A006724, with F(0) = 0.
pub fn fixed_from_bfile(terms: &BTreeMap<usize, u128>, n: usize) -> Result<Vec<u128>, String> {
    (0..=n)
        .map(|w| {
            if w == 0 {
                Ok(0)
            } else {
                terms
                    .get(&w)
                    .copied()
                    .ok_or(format!("the b-file has no F({w})"))
            }
        })
        .collect()
}

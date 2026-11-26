//! `strips`, `search`, `combine` and `parts`: a run split into jobs, against `components`.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const BIN: &str = env!("CARGO_BIN_EXE_a000104");

/// A directory under the system temporary directory, removed when dropped.
struct Temp(PathBuf);

impl Temp {
    fn new(name: &str) -> Temp {
        let path =
            std::env::temp_dir().join(format!("a000104-combine-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&path);
        fs::create_dir_all(&path).unwrap();
        Temp(path)
    }

    fn sub(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for Temp {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn run(args: &[&str]) -> Output {
    Command::new(BIN).args(args).output().unwrap()
}

/// stdout of a run that must succeed.
fn ok(args: &[&str]) -> Vec<u8> {
    let out = run(args);
    assert!(
        out.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    out.stdout
}

/// stderr of a run that must fail.
fn refused(args: &[&str]) -> String {
    let out = run(args);
    assert!(!out.status.success(), "{args:?} should fail");
    String::from_utf8_lossy(&out.stderr).into_owned()
}

fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

/// `combine n` over `dirs`.
fn combine(n: &str, dirs: &[&Path]) -> Output {
    let mut args = vec!["combine", n];
    args.extend(dirs.iter().map(|d| s(d)));
    run(&args)
}

#[test]
fn a_sweep_and_a_search_combine_to_components() {
    let t = Temp::new("two");
    let (sw, se) = (t.sub("sweep"), t.sub("search"));
    let want = ok(&["components", "32", "--r2", "both"]);
    let strips = ok(&["strips", "32", "--checkpoint-dir", s(&sw)]);
    let search = ok(&["search", "32", "--checkpoint-dir", s(&se)]);
    let out = combine("32", &[&sw, &se]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert_eq!(out.stdout, want);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("R2 by center, transfer matrix vs search: agree"), "{err}");
    assert!(err.contains("subgroup sums: whole"), "{err}");
    // `strips` prints n, F, R2 and `search` n, R2, R4, M, D, as `components` has them.
    let rows = |b: &[u8]| -> Vec<Vec<String>> {
        String::from_utf8_lossy(b)
            .lines()
            .map(|l| l.split(' ').map(String::from).collect())
            .collect()
    };
    let (want, strips, search) = (rows(&want), rows(&strips), rows(&search));
    for (i, r) in strips.iter().enumerate() {
        assert_eq!(*r, [&want[i + 1][..1], &want[i + 1][1..3]].concat());
    }
    for (r, w) in search.iter().zip(&want) {
        assert_eq!(*r, [&w[..1], &w[2..6]].concat());
    }
}

#[test]
fn five_jobs_and_a_split_search_combine_to_components() {
    let t = Temp::new("five");
    let want = ok(&["components", "32", "--r2", "both"]);
    let mut dirs = Vec::new();
    for m in ["2^64", "2^61-1"] {
        for ws in ["16", "1-15"] {
            let d = t.sub(&format!("strips-{}-{ws}", m.replace('^', "")));
            ok(&["strips", "32", "--modulus", m, "--strips", ws, "--checkpoint-dir", s(&d)]);
            dirs.push(d);
        }
    }
    for i in 0..3 {
        let d = t.sub(&format!("search-{i}"));
        let printed = ok(&["search", "32", "--units", &format!("{i}/3"), "--checkpoint-dir", s(&d)]);
        assert!(printed.is_empty(), "a part of the search prints nothing");
        dirs.push(d);
    }
    let refs: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    let out = combine("32", &refs);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert_eq!(out.stdout, want);
    // Without one job's directory, combine names what is missing.
    let err = String::from_utf8_lossy(&combine("32", &refs[1..]).stderr).into_owned();
    assert!(err.contains("strip 16 mod 2^64 is in none of the directories"), "{err}");
    let err = String::from_utf8_lossy(&combine("32", &refs[..6]).stderr).into_owned();
    assert!(err.contains("is in none of the directories"), "{err}");
}

#[test]
fn search_units_split_two_ways_sum_to_the_whole_search() {
    let t = Temp::new("units");
    let whole = ok(&["search", "30", "--checkpoint-dir", s(&t.sub("all"))]);
    ok(&["search", "30", "--units", "0/2", "--checkpoint-dir", s(&t.sub("a"))]);
    ok(&["search", "30", "--units", "1/2", "--checkpoint-dir", s(&t.sub("b"))]);
    let both = ok(&["parts", s(&t.sub("a")), s(&t.sub("b"))]);
    assert_eq!(both, ok(&["parts", s(&t.sub("all"))]));
    // parts adds up to the search's R2, R4, M and D.
    let text = String::from_utf8_lossy(&both).into_owned();
    let mut spines = vec![[0u64; 2]; 31];
    for l in text.lines().filter(|l| l.starts_with('M') || l.starts_with("D ")) {
        let v: Vec<&str> = l.split(' ').collect();
        let (w, c): (usize, u64) = (v[2].parse().unwrap(), v[3].parse().unwrap());
        spines[w][(v[0] == "D") as usize] += c;
    }
    let rows = text.lines().filter(|l| !l.starts_with('#') && l.as_bytes()[0].is_ascii_digit());
    for (row, want) in rows.zip(String::from_utf8_lossy(&whole).lines()) {
        let x: Vec<u64> = row.split(' ').map(|v| v.parse().unwrap()).collect();
        let w: Vec<u64> = want.split(' ').map(|v| v.parse().unwrap()).collect();
        let sums = [x[1] + 2 * x[2] + x[3], x[4] + x[5], x[6] + x[7], x[8]];
        assert_eq!(sums[..], w[1..], "n = {}", w[0]);
        assert_eq!(spines[w[0] as usize], [w[3], w[4]], "spines at n = {}", w[0]);
    }
}

#[test]
fn combine_refuses_files_of_other_runs() {
    let t = Temp::new("refuse");
    let (sw, se) = (t.sub("sweep"), t.sub("search"));
    ok(&["strips", "24", "--checkpoint-dir", s(&sw)]);
    ok(&["search", "24", "--checkpoint-dir", s(&se)]);
    assert!(combine("24", &[&sw, &se]).status.success());

    let err = String::from_utf8_lossy(&combine("26", &[&sw, &se]).stderr).into_owned();
    assert!(err.contains("holds a run to n = 24"), "{err}");

    let other = t.sub("other");
    fs::create_dir(&other).unwrap();
    for e in fs::read_dir(&se).unwrap().flatten() {
        fs::copy(e.path(), other.join(e.file_name())).unwrap();
    }
    let settings = other.join("settings");
    let text = fs::read_to_string(&settings).unwrap();
    let commit = text.lines().find(|l| l.starts_with("commit ")).unwrap();
    fs::write(&settings, text.replace(commit, "commit 0000000")).unwrap();
    let err = String::from_utf8_lossy(&combine("24", &[&sw, &other]).stderr).into_owned();
    assert!(err.contains("a run's jobs build one commit"), "{err}");

    let strip = sw.join("strip-12.2^64");
    let saved = fs::read(&strip).unwrap();
    fs::remove_file(&strip).unwrap();
    let err = String::from_utf8_lossy(&combine("24", &[&sw, &se]).stderr).into_owned();
    assert!(err.contains("no strip-12.2^64"), "{err}");
    let mut bad = saved.clone();
    bad[100] ^= 1;
    fs::write(&strip, &bad).unwrap();
    let err = String::from_utf8_lossy(&combine("24", &[&sw, &se]).stderr).into_owned();
    assert!(err.contains("strip-12.2^64 is damaged"), "{err}");
    fs::write(&strip, &saved).unwrap();

    let unit = fs::read_dir(&se)
        .unwrap()
        .flatten()
        .find(|e| e.file_name().to_string_lossy().starts_with("unit-"))
        .unwrap()
        .path();
    fs::remove_file(&unit).unwrap();
    let err = String::from_utf8_lossy(&combine("24", &[&sw, &se]).stderr).into_owned();
    assert!(err.contains("is in none of the directories"), "{err}");

    assert!(refused(&["strips", "24", "--modulus", "2^61-1", "--checkpoint-dir", s(&t.sub("x"))])
        .contains("runs mod 2^64"));
    assert!(refused(&["strips", "24", "--strips", "13", "--checkpoint-dir", s(&t.sub("x"))])
        .contains("within 1 to 12"));
    assert!(refused(&["strips", "24"]).contains("pass one"));
}

#[test]
fn copies_of_a_file_in_two_directories_must_match() {
    let t = Temp::new("dup");
    let (a, b, se) = (t.sub("a"), t.sub("b"), t.sub("search"));
    ok(&["strips", "24", "--checkpoint-dir", s(&a)]);
    ok(&["strips", "24", "--strips", "1-12", "--checkpoint-dir", s(&b)]);
    ok(&["search", "24", "--checkpoint-dir", s(&se)]);
    assert!(combine("24", &[&a, &b, &se]).status.success());
    // Directories of sweeps with other flags, and a changed copy of a strip, are refused.
    let c = t.sub("c");
    ok(&["strips", "24", "--no-merge", "--checkpoint-dir", s(&c)]);
    let err = String::from_utf8_lossy(&combine("24", &[&a, &c, &se]).stderr).into_owned();
    assert!(err.contains("hold sweeps with other flags"), "{err}");
    let one = fs::read(a.join("strip-5.2^64")).unwrap();
    let mut other = one.clone();
    other[90] ^= 1;
    fs::write(b.join("strip-5.2^64"), &other).unwrap();
    let err = String::from_utf8_lossy(&combine("24", &[&a, &b, &se]).stderr).into_owned();
    assert!(err.contains("strip-5.2^64"), "{err}");
}

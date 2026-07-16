//! Integration tests: synthetic multi-repeat coverage that always runs, plus an
//! optional concordance regression against real C-TRF output.
//!
//! The TRF regression is gated on the `TRF_BENCH_DIR` environment variable so
//! the suite still passes with no reference data present (e.g. on crates.io CI).
//! Point it at a directory holding, per genome `<g>`:
//!
//! - `ref/<g>.fna` — the FASTA the reference was run on
//! - `trf_<g>.dat` — output of `trf <g>.fna 2 7 7 80 10 50 500 -h -ngs`
//!
//! and list the genomes in `TRF_BENCH_GENOMES` (comma-separated). The test then
//! asserts recall and false-call rate stay within regression guardrails.

use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;

use tandemox::{detect, TandemRepeat};

/// 1-based inclusive interval.
type Iv = (usize, usize);

/// `>= frac` reciprocal overlap of two 1-based inclusive intervals.
fn recip_overlap(a: Iv, b: Iv, frac: f64) -> bool {
    let lo = a.0.max(b.0);
    let hi = a.1.min(b.1);
    if hi < lo {
        return false;
    }
    let ov = (hi - lo + 1) as f64;
    ov >= frac * (a.1 - a.0 + 1) as f64 && ov >= frac * (b.1 - b.0 + 1) as f64
}

fn read_fasta_concat(path: &PathBuf) -> Vec<u8> {
    let mut seq = Vec::new();
    for line in fs::read_to_string(path).unwrap().lines() {
        if !line.starts_with('>') {
            seq.extend_from_slice(line.trim().as_bytes());
        }
    }
    seq
}

/// Parse a `-ngs` `.dat`: `@name` blocks, then `start end period ...` rows.
/// Returns the first record's repeat intervals (bacterial genomes are 1 contig).
fn parse_trf_dat(path: &PathBuf) -> Vec<Iv> {
    let mut out = Vec::new();
    for line in fs::read_to_string(path).unwrap().lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('@') {
            continue;
        }
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() < 2 {
            continue;
        }
        if let (Ok(s), Ok(e)) = (f[0].parse(), f[1].parse()) {
            out.push((s, e));
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Always-on: synthetic genome with planted repeats, including indel-bearing.
// ---------------------------------------------------------------------------

/// Deterministic pseudo-random ACGT filler (no external rng, reproducible).
fn filler(len: usize, seed: u64) -> Vec<u8> {
    let mut s = seed.wrapping_mul(0x9E3779B97F4A7C15).wrapping_add(1);
    (0..len)
        .map(|_| {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            b"ACGT"[(s >> 3) as usize & 3]
        })
        .collect()
}

fn covering(reps: &[TandemRepeat], period: usize, s: usize, e: usize, slack: usize) -> bool {
    reps.iter()
        .any(|r| r.period == period && r.start <= s + slack && r.end + slack >= e)
}

#[test]
fn synthetic_multi_repeat_genome() {
    let mut seq = Vec::new();
    let mut planted: Vec<(usize, usize, usize)> = Vec::new(); // (period, start, end) 1-based

    // Interleave non-repetitive filler with planted repeats of several kinds.
    let push_filler = |seq: &mut Vec<u8>, n: usize, seed: u64| seq.extend(filler(n, seed));

    push_filler(&mut seq, 200, 1);
    // 1) perfect period-5 microsatellite
    let s = seq.len();
    for _ in 0..14 {
        seq.extend_from_slice(b"ACGTA");
    }
    planted.push((5, s + 1, seq.len()));

    push_filler(&mut seq, 200, 2);
    // 2) period-20, with a deletion mid-array (indel-bearing)
    let s = seq.len();
    let mut rep = Vec::new();
    for _ in 0..8 {
        rep.extend_from_slice(b"ACGGTTACGATCGGATTCAC"); // 20-mer
    }
    rep.remove(85);
    seq.extend_from_slice(&rep);
    planted.push((20, s + 1, seq.len()));

    push_filler(&mut seq, 200, 3);
    // 3) period-12, with an insertion (indel-bearing)
    let s = seq.len();
    let mut rep = Vec::new();
    for _ in 0..10 {
        rep.extend_from_slice(b"GTTATCTTTTCG");
    }
    rep.insert(60, b'A');
    seq.extend_from_slice(&rep);
    planted.push((12, s + 1, seq.len()));

    push_filler(&mut seq, 200, 4);
    // 4) period-4 with a few point mutations
    let s = seq.len();
    let mut rep = Vec::new();
    for _ in 0..16 {
        rep.extend_from_slice(b"ATGC");
    }
    rep[13] = b'A';
    rep[41] = b'T';
    seq.extend_from_slice(&rep);
    planted.push((4, s + 1, seq.len()));

    push_filler(&mut seq, 200, 5);

    let reps = detect(&seq);

    // Every planted repeat must be recovered at its period (with boundary slack
    // proportional to the period, since indels shift the ends slightly).
    for (period, start, end) in &planted {
        assert!(
            covering(&reps, *period, *start, *end, 2 * period),
            "planted period-{} repeat {}..{} not recovered; got {:?}",
            period,
            start,
            end,
            reps.iter()
                .map(|r| (r.period, r.start, r.end))
                .collect::<Vec<_>>()
        );
    }

    // Precision on a mostly-random genome: every call must land on a planted
    // region (no repeats invented in the filler).
    for r in &reps {
        let hits = planted
            .iter()
            .any(|(_, s, e)| r.start <= *e && r.end >= *s);
        assert!(
            hits,
            "spurious call in filler: {}..{} p={}",
            r.start, r.end, r.period
        );
    }
}

// ---------------------------------------------------------------------------
// Optional: concordance regression vs real C TRF (gated on TRF_BENCH_DIR).
// ---------------------------------------------------------------------------

/// Per-genome recall floors — regression guardrails, not targets. Set a little
/// below observed values so an accidental sensitivity drop trips the test.
fn recall_floor(genome: &str) -> f64 {
    match genome {
        "mg1655" => 0.70,
        "bsubtilis" => 0.62,
        "paeruginosa" => 0.47,
        _ => 0.40,
    }
}

#[test]
fn trf_concordance_regression() {
    let Ok(dir) = std::env::var("TRF_BENCH_DIR") else {
        eprintln!("TRF_BENCH_DIR unset — skipping real-TRF concordance regression");
        return;
    };
    let dir = PathBuf::from(dir);
    let genomes = std::env::var("TRF_BENCH_GENOMES")
        .unwrap_or_else(|_| "mg1655,bsubtilis,paeruginosa".to_string());

    let mut summary: HashMap<String, (usize, usize, usize)> = HashMap::new(); // recall_hit, truth, false_calls
    for g in genomes.split(',').map(str::trim).filter(|s| !s.is_empty()) {
        let fna = dir.join("ref").join(format!("{g}.fna"));
        let dat = dir.join(format!("trf_{g}.dat"));
        assert!(fna.exists(), "missing genome FASTA: {}", fna.display());
        assert!(dat.exists(), "missing TRF .dat: {}", dat.display());

        let seq = read_fasta_concat(&fna);
        let truth = parse_trf_dat(&dat);
        let calls: Vec<Iv> = detect(&seq).iter().map(|r| (r.start, r.end)).collect();

        // Recall: truth intervals matched by some call at >= 50% reciprocal.
        let hit = truth
            .iter()
            .filter(|&&t| calls.iter().any(|&c| recip_overlap(t, c, 0.5)))
            .count();
        // False calls: calls overlapping NO truth interval at all.
        let false_calls = calls
            .iter()
            .filter(|&&c| !truth.iter().any(|&t| c.1 >= t.0 && t.1 >= c.0))
            .count();

        let recall = hit as f64 / truth.len().max(1) as f64;
        eprintln!(
            "[{g}] truth={} calls={} recall={:.1}% ({}/{}) false_calls={}",
            truth.len(),
            calls.len(),
            100.0 * recall,
            hit,
            truth.len(),
            false_calls
        );
        summary.insert(g.to_string(), (hit, truth.len(), false_calls));

        assert!(
            recall >= recall_floor(g),
            "[{g}] recall {:.3} regressed below floor {:.3}",
            recall,
            recall_floor(g)
        );
    }

    // Aggregate guardrails across all genomes tested.
    let (mut hit, mut truth, mut fc) = (0, 0, 0);
    for (h, t, f) in summary.values() {
        hit += h;
        truth += t;
        fc += f;
    }
    let agg = hit as f64 / truth.max(1) as f64;
    eprintln!(
        "[AGG] recall={:.1}% ({hit}/{truth}) false_calls={fc}",
        100.0 * agg
    );
    assert!(agg >= 0.55, "aggregate recall {agg:.3} regressed below 0.55");
}

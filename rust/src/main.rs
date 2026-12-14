#![forbid(unsafe_code)]
//! Drop-in zero-crate, 100% safe Rust CLI for PhasedDeconv v1.0.0:
//!   phaseddeconv-rs pileup <bam> -r <ref> -o <out> [--cis-out <tsv>] [--prior-free] [-t <threads>]

mod bam;
mod engine;
mod inflate;
mod stats;

use std::env;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::process;
use std::sync::Mutex;
use std::thread;
use std::time::Instant;

use bam::{load_fasta_dict, load_npz_priors, BamReader, BamRecord};
use engine::{run_chrom_pileup, CisPair, SiteResult};
use stats::{CalibrationPriors, PhasedDeconvConfig, MOD_CODE_SHORT};

struct CliArgs {
    bam: String,
    ref_fa: String,
    out: String,
    cis_out: Option<String>,
    chrom: Option<String>,
    priors: Option<String>,
    prior_free: bool,
    peak_threshold: f64,
    fdr: f64,
    min_stoich: f64,
    min_cov: usize,
    min_mapq: u8,
    ood_err: f64,
    threads: usize,
    called_only: bool,
}

fn print_help() {
    eprintln!(
        "phaseddeconv-rs 1.0.0 — Zero-IVT Post-Dorado RNA004 Multi-Modification Engine\n\n\
         USAGE:\n  \
           phaseddeconv-rs pileup <BAM> -r <REF.fa[.gz]> -o <OUT.bed> [OPTIONS]\n\n\
         OPTIONS:\n  \
           -r, --ref <PATH>           Reference FASTA (.fa or .fa.gz) [required]\n  \
           -o, --out <PATH>           Output 23-column extended bedMethyl TSV [required]\n  \
           --cis-out <PATH>           Optional output TSV for validated cis co-modification pairs\n  \
           --chrom <NAME>             Optional single chromosome filter\n  \
           --priors <PATH.npz>        Optional synthetic priors .npz (disables --prior-free)\n  \
           --prior-free               Self-calibrating zero-prior mode (default if --priors omitted)\n  \
           --peak-threshold <0.98|0.95>  Bimodal peak ML cutoff (default: 0.98)\n  \
           --fdr <FLOAT>              1-stage DDR (2018) DBH-SD FDR alpha (default: 0.05)\n  \
           --min-stoich <FLOAT>       Minimum excess peak stoichiometry (default: 0.05)\n  \
           --min-cov <INT>            Minimum aligned coverage (default: 20)\n  \
           --min-mapq <INT>           Minimum MAPQ (default: 10)\n  \
           --ood-err <FLOAT>          CIGAR error threshold for OOD_WARNING (default: 0.45)\n  \
           -t, --threads <INT>        Parallel chromosome worker threads (default: 1)\n  \
           --called-only              Write only FDR-called sites\n  \
           -h, --help                 Show this help message"
    );
}

fn parse_args() -> Result<CliArgs, String> {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 || args.iter().any(|a| a == "-h" || a == "--help") {
        print_help();
        process::exit(0);
    }
    let mut i = 1usize;
    if args[i] == "pileup" {
        i += 1;
    }
    let mut bam: Option<String> = None;
    let mut ref_fa: Option<String> = None;
    let mut out: Option<String> = None;
    let mut cis_out: Option<String> = None;
    let mut chrom: Option<String> = None;
    let mut priors: Option<String> = None;
    let mut prior_free = false;
    let mut peak_threshold = 0.98_f64;
    let mut fdr = 0.05_f64;
    let mut min_stoich = 0.05_f64;
    let mut min_cov = 20usize;
    let mut min_mapq = 10u8;
    let mut ood_err = 0.45_f64;
    let mut threads = 1usize;
    let mut called_only = false;

    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-r" | "--ref" => {
                i += 1;
                ref_fa = Some(args.get(i).ok_or("Missing value for --ref")?.clone());
            }
            "-o" | "--out" => {
                i += 1;
                out = Some(args.get(i).ok_or("Missing value for --out")?.clone());
            }
            "--cis-out" => {
                i += 1;
                cis_out = Some(args.get(i).ok_or("Missing value for --cis-out")?.clone());
            }
            "--chrom" => {
                i += 1;
                chrom = Some(args.get(i).ok_or("Missing value for --chrom")?.clone());
            }
            "--priors" => {
                i += 1;
                priors = Some(args.get(i).ok_or("Missing value for --priors")?.clone());
            }
            "--prior-free" => prior_free = true,
            "--peak-threshold" => {
                i += 1;
                peak_threshold = args.get(i).ok_or("Missing --peak-threshold")?.parse().map_err(|_| "Bad --peak-threshold")?;
            }
            "--fdr" => {
                i += 1;
                fdr = args.get(i).ok_or("Missing --fdr")?.parse().map_err(|_| "Bad --fdr")?;
            }
            "--min-stoich" => {
                i += 1;
                min_stoich = args.get(i).ok_or("Missing --min-stoich")?.parse().map_err(|_| "Bad --min-stoich")?;
            }
            "--min-cov" => {
                i += 1;
                min_cov = args.get(i).ok_or("Missing --min-cov")?.parse().map_err(|_| "Bad --min-cov")?;
            }
            "--min-mapq" => {
                i += 1;
                min_mapq = args.get(i).ok_or("Missing --min-mapq")?.parse().map_err(|_| "Bad --min-mapq")?;
            }
            "--ood-err" => {
                i += 1;
                ood_err = args.get(i).ok_or("Missing --ood-err")?.parse().map_err(|_| "Bad --ood-err")?;
            }
            "-t" | "--threads" => {
                i += 1;
                threads = args.get(i).ok_or("Missing --threads")?.parse().map_err(|_| "Bad --threads")?;
            }
            "--called-only" => called_only = true,
            _ if !a.starts_with('-') && bam.is_none() => bam = Some(a.to_string()),
            _ => return Err(format!("Unknown argument: {}", a)),
        }
        i += 1;
    }

    if priors.is_none() {
        prior_free = true;
    }

    Ok(CliArgs {
        bam: bam.ok_or("Missing positional <BAM> path")?,
        ref_fa: ref_fa.ok_or("Missing required -r/--ref FASTA")?,
        out: out.ok_or("Missing required -o/--out bedMethyl path")?,
        cis_out,
        chrom,
        priors,
        prior_free,
        peak_threshold,
        fdr,
        min_stoich,
        min_cov,
        min_mapq,
        ood_err,
        threads: threads.max(1),
        called_only,
    })
}

fn write_bedmethyl(sites: &[SiteResult], out_path: &str, called_only: bool) -> Result<(), String> {
    let f = File::create(out_path).map_err(|e| format!("Failed to create {}: {}", out_path, e))?;
    let mut w = BufWriter::with_capacity(4 << 20, f);
    writeln!(
        w,
        "#chrom\tstart\tend\tmod_code\tscore\tstrand\tthickStart\tthickEnd\tcolor\t\
         N_valid_cov\tpct_mod_called\tpct_mod_unshrunk\traw_r80\traw_r98\t\
         p_phased\tp_shape\tp_iut\tq_iut_dbh\trank_score\thas_active_nb\tcigar_err\tood_warning\tcalled"
    )
    .map_err(|e| e.to_string())?;
    for r in sites {
        if called_only && !r.called {
            continue;
        }
        let code = MOD_CODE_SHORT[r.ch];
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t255,0,0\t{}\t{:.2}\t{:.2}\t{:.4}\t{:.4}\t{:.3e}\t{:.3e}\t{:.3e}\t{:.3e}\t{:.5}\t{}\t{:.4}\t{}\t{}",
            r.chrom,
            r.pos,
            r.pos + 1,
            code,
            r.cov,
            r.strand,
            r.pos,
            r.pos + 1,
            r.cov,
            r.pi_called * 100.0,
            r.pi_unshrunk * 100.0,
            r.r80,
            r.r98,
            r.p_phased,
            r.p_shape,
            r.p_iut,
            r.q_iut,
            r.rank_score,
            if r.has_nb { 1 } else { 0 },
            r.cigar_err,
            if r.ood_warn { 1 } else { 0 },
            if r.called { 1 } else { 0 },
        )
        .map_err(|e| e.to_string())?;
    }
    w.flush().map_err(|e| e.to_string())
}

fn write_cis(cis: &[CisPair], out_path: &str) -> Result<(), String> {
    let f = File::create(out_path).map_err(|e| format!("Failed to create {}: {}", out_path, e))?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "chrom\tstrand\tpos1\tmod1\tpos2\tmod2\tdist\tn_shared\tc00\tc01\tc10\tc11\todds_ratio\tfisher_p\tq_fisher"
    )
    .map_err(|e| e.to_string())?;
    for p in cis {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3e}\t{:.3e}",
            p.chrom,
            p.strand,
            p.pos1,
            p.mod1,
            p.pos2,
            p.mod2,
            p.dist,
            p.n_shared,
            p.c00,
            p.c01,
            p.c10,
            p.c11,
            p.odds_ratio,
            p.fisher_p,
            p.q_fisher
        )
        .map_err(|e| e.to_string())?;
    }
    w.flush().map_err(|e| e.to_string())
}

fn run() -> Result<(), String> {
    let t0 = Instant::now();
    let args = parse_args()?;
    let refs = load_fasta_dict(&args.ref_fa)?;
    let cfg = PhasedDeconvConfig {
        peak_thresh_idx: if args.peak_threshold >= 0.97 { 5 } else { 4 },
        fdr_alpha: args.fdr,
        min_stoich: args.min_stoich,
        min_cov: args.min_cov,
        ood_cigar_err: args.ood_err,
        prior_free: args.prior_free,
        ..PhasedDeconvConfig::default()
    };
    let priors_opt: Option<CalibrationPriors> = if cfg.prior_free {
        None
    } else {
        Some(load_npz_priors(args.priors.as_ref().unwrap())?)
    };

    let mut reader = BamReader::open(&args.bam, args.min_mapq)?;
    if reader.ref_names.is_empty() {
        return Err("Input BAM has no standard BAM header.".to_string());
    }
    let ref_names = reader.ref_names.clone();

    // Group coordinate-sorted BAM records by chromosome
    let mut chrom_batches: Vec<(usize, String, Vec<BamRecord>)> = Vec::new();
    let mut cur_rid: Option<i32> = None;
    let mut cur_buf: Vec<BamRecord> = Vec::new();

    let mut push_batch = |rid_opt: Option<i32>, buf: &mut Vec<BamRecord>| {
        if let Some(rid) = rid_opt {
            if rid >= 0 && (rid as usize) < ref_names.len() && !buf.is_empty() {
                let cname = &ref_names[rid as usize];
                let ok_chr = args.chrom.as_ref().map(|c| c == cname).unwrap_or(true);
                if ok_chr && refs.contains_key(cname) {
                    let idx = chrom_batches.len();
                    chrom_batches.push((idx, cname.clone(), std::mem::take(buf)));
                }
            }
        }
        buf.clear();
    };

    while let Some(rec) = reader.next_record()? {
        if cur_rid.is_none() {
            cur_rid = Some(rec.rid);
        } else if cur_rid != Some(rec.rid) {
            push_batch(cur_rid, &mut cur_buf);
            cur_rid = Some(rec.rid);
        }
        cur_buf.push(rec);
    }
    push_batch(cur_rid, &mut cur_buf);

    let mut results_ordered: Vec<Option<(Vec<SiteResult>, Vec<CisPair>, usize)>> =
        (0..chrom_batches.len()).map(|_| None).collect();

    if args.threads <= 1 || chrom_batches.len() <= 1 {
        for (idx, cname, recs) in &chrom_batches {
            let ref_seq = &refs[cname];
            results_ordered[*idx] = Some(run_chrom_pileup(
                recs,
                ref_seq,
                cname,
                priors_opt.as_ref(),
                &cfg,
            ));
        }
    } else {
        // Bounded multithreaded work queue using std::thread::scope (zero external crates!)
        let queue = Mutex::new(0usize);
        let out_slot = Mutex::new(results_ordered);
        let n_workers = args.threads.min(chrom_batches.len());
        thread::scope(|s| {
            for _ in 0..n_workers {
                s.spawn(|| loop {
                    let job_i = {
                        let mut q = queue.lock().unwrap();
                        if *q >= chrom_batches.len() {
                            break;
                        }
                        let cur = *q;
                        *q += 1;
                        cur
                    };
                    let (idx, ref cname, ref recs) = chrom_batches[job_i];
                    let ref_seq = &refs[cname];
                    let res = run_chrom_pileup(recs, ref_seq, cname, priors_opt.as_ref(), &cfg);
                    out_slot.lock().unwrap()[idx] = Some(res);
                });
            }
        });
        results_ordered = out_slot.into_inner().unwrap();
    }

    let mut all_sites: Vec<SiteResult> = Vec::new();
    let mut all_cis: Vec<CisPair> = Vec::new();
    let mut tot_reads = 0usize;
    for item in results_ordered.into_iter().flatten() {
        all_sites.extend(item.0);
        all_cis.extend(item.1);
        tot_reads += item.2;
    }

    write_bedmethyl(&all_sites, &args.out, args.called_only)?;
    if let Some(cp) = &args.cis_out {
        write_cis(&all_cis, cp)?;
    }
    let n_called = all_sites.iter().filter(|r| r.called).count();
    eprintln!(
        "[phaseddeconv-rs pileup] Processed {} reads | {} covered sites | {} called (1-stage DBH-FDR<={}) | {} cis co-mod pairs in {:.2}s -> {}",
        tot_reads,
        all_sites.len(),
        n_called,
        cfg.fdr_alpha,
        all_cis.len(),
        t0.elapsed().as_secs_f64(),
        args.out
    );
    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("ERROR: {}", e);
        process::exit(1);
    }
}

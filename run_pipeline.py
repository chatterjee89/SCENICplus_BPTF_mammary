#!/usr/bin/env python
"""
run_pipeline.py — SCENIC+ master pipeline orchestrator
Runs all steps in sequence with per-step timing, live progress monitoring,
and a rolling status table.  Cleans stale outputs before starting.

Usage:
  conda run -n scenicplus python run_pipeline.py
  conda run -n scenicplus python run_pipeline.py --resume-from 4
  conda run -n scenicplus python run_pipeline.py --dry-run

AI usage note: this orchestrator and the numbered pipeline steps it calls
(00-08 below) were written by Claude (Anthropic) and reviewed/validated by
the author at each step. See AI_DISCLOSURE.md for the full repo-wide
disclosure.
"""
import os, sys, subprocess, time, threading, argparse, shutil, glob
from datetime import datetime, timedelta
from pathlib import Path

# ─── Paths ────────────────────────────────────────────────────────────────────
BASE    = os.path.expanduser("~/Documents/Coding/BPTF_scDataset/pySCENIC")
SCRIPTS = os.path.join(BASE, "scripts")
LOGS    = os.path.join(BASE, "logs")
OUT     = os.path.join(BASE, "output")
FIG     = os.path.join(BASE, "figures")
CONDA   = os.path.expanduser("~/miniforge3/envs/scenicplus")
PYTHON  = os.path.join(CONDA, "bin/python")
RSCRIPT = "/usr/local/bin/Rscript"

os.makedirs(LOGS, exist_ok=True)

# ─── Step definitions ─────────────────────────────────────────────────────────
# (id, label, command_args, sentinel_file, est_minutes)
STEPS = [
    (1,  "Build consensus peaks",
     [PYTHON, "-u", os.path.join(SCRIPTS, "00_build_consensus.py")],
     os.path.join(BASE, "data/ATAC/consensus_peaks.bed"),
     5),
    (2,  "Count fragments  (Signac/R)",
     [RSCRIPT, os.path.join(SCRIPTS, "00b_count_fragments.R")],
     os.path.join(BASE, "data/ATAC/peak_counts_binary.mtx"),
     25),
    (3,  "cisTopic LDA (8 models)",
     [PYTHON, "-u", os.path.join(SCRIPTS, "01_pycisTopic.py")],
     os.path.join(OUT, "cistopic/cistopic_obj.pkl"),
     180),
    (4,  "pycisTarget motif enrichment",
     [PYTHON, "-u", os.path.join(SCRIPTS, "02_pycisTarget.py")],
     os.path.join(OUT, "cistarget/combined_menr.pkl"),
     120),
    (5,  "SCENIC+ eGRN inference",
     [PYTHON, "-u", os.path.join(SCRIPTS, "03_SCENIC_plus.py")],
     os.path.join(OUT, "scenicplus/eregulons.csv"),
     90),
    (6,  "Core plots + RSS",
     [PYTHON, "-u", os.path.join(SCRIPTS, "04_plots.py")],
     os.path.join(FIG, "scenicplus/rss/RSS_plot_Gene_based.pdf"),
     15),
    (7,  "Differential eRegulon (KO vs WT)",
     [PYTHON, "-u", os.path.join(SCRIPTS, "05_KO_vs_WT_eRegulon.py")],
     os.path.join(OUT, "diff_eregulon/diff_eRegulon_all_KOvWT.csv"),
     15),
    (8,  "Differential topics (KO vs WT)",
     [PYTHON, "-u", os.path.join(SCRIPTS, "06_differential_topics.py")],
     os.path.join(OUT, "diff_topics/diff_topics_KOvWT.csv"),
     10),
    (9,  "Zbtb16 manual eRegulon",
     [PYTHON, "-u", os.path.join(SCRIPTS, "07_Zbtb16_manual_eRegulon.py")],
     os.path.join(OUT, "Zbtb16/Zbtb16_R2G_links.csv"),
     10),
    (10, "R plots (volcanos, heatmaps, locus)",
     None,   # multi-command — handled specially below
     os.path.join(FIG, "Zbtb16/Zbtb16_R2G_locus_accessibility.pdf"),
     15),
]

R_PLOT_SCRIPTS = [
    "compute_rss.py",
    "plot_eRegulon_volcano.R",
    "plot_diff_topic_volcano.R",
    "plot_Zbtb16_target_volcano.R",
    "plot_Zbtb16_targets_volcano.R",
    "plot_Zbtb16_R2G_barplot.R",
    "export_Zbtb16_R2G_accessibility.py",
    "plot_Zbtb16_locus.py",
    "plot_cell_topic_heatmap.py",
    "plot_eRegulon_heatmap.py",
    "plot_TF_topic_heatmap.py",
]

# ─── Helpers ──────────────────────────────────────────────────────────────────
WIDTH = 70

def hms(seconds):
    s = int(seconds)
    h, rem = divmod(s, 3600)
    m, sec = divmod(rem, 60)
    return f"{h:02d}:{m:02d}:{sec:02d}"

def bar(frac, width=40):
    filled = int(frac * width)
    return "█" * filled + "░" * (width - filled)

def print_header(step_id, label, n_total):
    print()
    print("═" * WIDTH)
    print(f"  Step {step_id}/{n_total}  │  {label}")
    print(f"  Started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print("═" * WIDTH)
    sys.stdout.flush()

def print_footer(step_id, label, elapsed_s, ok=True):
    status = "✓  DONE" if ok else "✗  FAILED"
    print("─" * WIDTH)
    print(f"  {status}  │  Step {step_id}  │  {label}")
    print(f"  Elapsed: {hms(elapsed_s)}")
    print("═" * WIDTH)
    sys.stdout.flush()

def monitor_cistopic_progress(models_dir, n_models=8, stop_event=None):
    """Thread: watch models/ dir and print progress while LDA runs."""
    target_names = {"Topic5","Topic10","Topic15","Topic20",
                    "Topic25","Topic30","Topic35","Topic40"}
    seen = set()
    while not stop_event.is_set():
        done = {os.path.splitext(f)[0]
                for f in os.listdir(models_dir)
                if f.endswith(".pkl") and os.path.splitext(f)[0] in target_names}
        new = done - seen
        for t in sorted(new):
            print(f"    ✓  LDA model {t} complete  ({len(done)}/{n_models})")
            sys.stdout.flush()
        seen = done
        time.sleep(10)

def monitor_cistarget_progress(topics_dir, n_topics, stop_event=None):
    """Thread: watch cistarget output dir and print progress."""
    seen = set()
    while not stop_event.is_set():
        done = {f for f in os.listdir(topics_dir) if f.endswith("_All.pkl")}
        new = done - seen
        for t in sorted(new):
            print(f"    ✓  cisTarget topic {t}  ({len(done)}/{n_topics})")
            sys.stdout.flush()
        seen = done
        time.sleep(15)

def run_step(step_id, label, cmd, log_path, dry_run=False):
    """Run a shell command, stream output, return (ok, elapsed_seconds)."""
    if dry_run:
        print(f"  [DRY RUN] would run: {' '.join(cmd)}")
        return True, 0.0
    t0 = time.time()
    stop_event = threading.Event()
    monitor_thread = None

    # Start a background monitor thread for long steps
    if step_id == 3:
        models_dir = os.path.join(OUT, "cistopic/models")
        os.makedirs(models_dir, exist_ok=True)
        monitor_thread = threading.Thread(
            target=monitor_cistopic_progress,
            args=(models_dir, 8, stop_event), daemon=True)
        monitor_thread.start()
    elif step_id == 4:
        topics_dir = os.path.join(OUT, "cistarget/screen_v10_regions")
        os.makedirs(topics_dir, exist_ok=True)
        monitor_thread = threading.Thread(
            target=monitor_cistarget_progress,
            args=(topics_dir, 30, stop_event), daemon=True)
        monitor_thread.start()

    with open(log_path, "w") as log_fh:
        proc = subprocess.Popen(
            cmd, cwd=BASE,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, bufsize=1)
        for line in proc.stdout:
            sys.stdout.write("  " + line)
            log_fh.write(line)
            sys.stdout.flush()
        proc.wait()

    stop_event.set()
    elapsed = time.time() - t0
    return proc.returncode == 0, elapsed

# ─── Cleanup ──────────────────────────────────────────────────────────────────
STALE_OUTPUT_DIRS = [
    os.path.join(OUT, "cistopic"),
    os.path.join(OUT, "cistarget"),
    os.path.join(OUT, "scenicplus"),
    os.path.join(OUT, "diff_eregulon"),
    os.path.join(OUT, "diff_topics"),
    os.path.join(OUT, "Zbtb16"),
]
STALE_FIGURE_DIRS = [
    os.path.join(FIG, "cistopic"),
    os.path.join(FIG, "cistarget"),
    os.path.join(FIG, "scenicplus"),
    os.path.join(FIG, "Zbtb16"),
]

def cleanup_stale(dry_run=False):
    print("\n── Removing stale outputs ──")
    for d in STALE_OUTPUT_DIRS + STALE_FIGURE_DIRS:
        if os.path.isdir(d):
            if dry_run:
                print(f"  [DRY RUN] rm -rf {d}")
            else:
                shutil.rmtree(d)
                print(f"  removed {d}")
    # Remove old ATAC peak files that will be replaced
    for f in ["peaks.txt", "peaks.bed",
              "peak_counts_raw.mtx", "peak_counts_binary.mtx",
              "consensus_peaks.bed"]:
        fp = os.path.join(BASE, "data/ATAC", f)
        if os.path.exists(fp):
            if dry_run:
                print(f"  [DRY RUN] rm {fp}")
            else:
                os.remove(fp)
                print(f"  removed {fp}")
    print()

# ─── Main ─────────────────────────────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--resume-from", type=int, default=1, metavar="N",
                        help="Resume from step N (1-10), skipping earlier steps")
    parser.add_argument("--dry-run", action="store_true",
                        help="Print commands without running them")
    args = parser.parse_args()

    n_total  = len(STEPS)
    wall_t0  = time.time()
    results  = {}

    # Banner
    print()
    print("╔" + "═" * (WIDTH - 2) + "╗")
    print("║  SCENIC+ Pipeline  │  BPTF KO vs WT Mammary Epithelial Cells" +
          " " * (WIDTH - 63) + "║")
    print("╚" + "═" * (WIDTH - 2) + "╝")
    print(f"  Started  : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"  Resume from step {args.resume_from}")
    print(f"  Dry run  : {args.dry_run}")
    print()

    if args.resume_from == 1 and not args.dry_run:
        cleanup_stale(dry_run=args.dry_run)

    # Recreate output dirs
    for d in STALE_OUTPUT_DIRS + STALE_FIGURE_DIRS + [LOGS]:
        os.makedirs(d, exist_ok=True)

    for step_id, label, cmd, sentinel, est_min in STEPS:
        if step_id < args.resume_from:
            results[step_id] = ("skipped", 0.0)
            continue

        print_header(step_id, label, n_total)

        log_path = os.path.join(LOGS, f"step{step_id:02d}_{label.split()[0].lower()}.log")

        if step_id == 10:
            # Run all R/Python plot scripts sequentially
            ok_all = True
            t0 = time.time()
            for script in R_PLOT_SCRIPTS:
                spath = os.path.join(SCRIPTS, script)
                if script.endswith(".py"):
                    sub_cmd = [PYTHON, "-u", spath]
                else:
                    sub_cmd = [RSCRIPT, spath]
                print(f"\n  ── {script} ──")
                log_sub = log_path.replace(".log", f"_{script}.log")
                ok, _ = run_step(step_id, script, sub_cmd, log_sub,
                                  dry_run=args.dry_run)
                if not ok:
                    print(f"  WARNING: {script} exited with error — continuing")
                    ok_all = False
            elapsed = time.time() - t0
            ok = ok_all
        else:
            ok, elapsed = run_step(step_id, label, cmd, log_path,
                                   dry_run=args.dry_run)

        results[step_id] = ("ok" if ok else "FAILED", elapsed)
        print_footer(step_id, label, elapsed, ok=ok)

        if not ok and not args.dry_run:
            print(f"\n  Pipeline aborted at step {step_id}.")
            print(f"  Check log: {log_path}")
            sys.exit(1)

    # ── Final summary table ──────────────────────────────────────────────────
    total_elapsed = time.time() - wall_t0
    print()
    print("╔" + "═" * (WIDTH - 2) + "╗")
    print("║  Pipeline Summary" + " " * (WIDTH - 20) + "║")
    print("╠" + "═" * (WIDTH - 2) + "╣")
    for step_id, label, *_ in STEPS:
        status, elapsed = results.get(step_id, ("skipped", 0.0))
        icon = "✓" if status == "ok" else ("·" if status == "skipped" else "✗")
        row = f"  {icon}  Step {step_id:2d}  {label:<40s}  {hms(elapsed)}"
        print(f"║{row:<{WIDTH-2}}║")
    print("╠" + "═" * (WIDTH - 2) + "╣")
    total_row = f"  Total wall time: {hms(total_elapsed)}"
    print(f"║{total_row:<{WIDTH-2}}║")
    print("╚" + "═" * (WIDTH - 2) + "╝")
    print()

if __name__ == "__main__":
    main()

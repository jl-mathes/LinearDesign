# Note: this script was mostly written by ChatGPT then spot checked 

#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function
import argparse
import csv
import os
import re
import subprocess
import sys
import time

# Py2/3 thread pool compat
try:
    from concurrent.futures import ThreadPoolExecutor, as_completed
except Exception:
    ThreadPoolExecutor = None
    as_completed = None

ENERGY_CAI_RE = re.compile(
    r"mRNA folding free energy:\s*([\-0-9.]+)\s*kcal/mol;\s*mRNA CAI:\s*([0-9.]+)\s*$"
)

AA_ALLOWED_RE = re.compile(r"[^ACDEFGHIKLMNPQRSTVWYXBZJUO\*]", re.I)  # permissive


def to_text(b):
    if b is None:
        return ""
    if sys.version_info[0] >= 3:
        if isinstance(b, bytes):
            return b.decode("utf-8", "replace")
        return str(b)
    else:
        if isinstance(b, unicode):  # noqa: F821
            return b.encode("utf-8")
        return b


def clean_aa(aa):
    if aa is None:
        return ""
    aa = aa.strip().replace(" ", "").replace("\t", "").replace("\r", "").replace("\n", "")
    aa = AA_ALLOWED_RE.sub("", aa)
    return aa.upper()


def parse_lambda_value(v):
    """
    Parse lambda from CSV. Returns float or None.
    Accepts '', None -> None. Raises ValueError for non-numeric.
    """
    if v is None:
        return None
    v = str(v).strip()
    if v == "":
        return None
    return float(v)


def run_lineardesign(exe_path, aa_seq, lam=None, cwd=None):
    cmd = [exe_path]
    if lam is not None:
        cmd += ["--lambda", str(lam)]

    stdin_data = aa_seq + "\n"
    if sys.version_info[0] >= 3:
        stdin_data = stdin_data.encode("utf-8")

    p = subprocess.Popen(
        cmd,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        cwd=cwd
    )
    out_b, err_b = p.communicate(stdin_data)
    return to_text(out_b), to_text(err_b), p.returncode


def parse_lineardesign_output(stdout_text):
    mrna = ""
    structure = ""
    energy = ""
    cai = ""

    for raw_line in stdout_text.splitlines():
        line = raw_line.strip()
        if line.startswith("mRNA sequence:"):
            mrna = line.split("mRNA sequence:", 1)[1].strip()
        elif line.startswith("mRNA structure:"):
            structure = line.split("mRNA structure:", 1)[1].strip()
        else:
            m = ENERGY_CAI_RE.search(line)
            if m:
                energy = m.group(1)
                cai = m.group(2)

    return {
        "output_mrna": mrna,
        "output_structure": structure,
        "output_free_energy_kcal_mol": energy,
        "output_cai": cai,
    }


def read_csv_rows(path):
    with open(path, "rb") as f:
        data = f.read()

    if sys.version_info[0] >= 3:
        text = data.decode("utf-8-sig", "replace")
        reader = csv.DictReader(text.splitlines(True))
        rows = list(reader)
        fieldnames = reader.fieldnames or []
    else:
        reader = csv.DictReader(data.splitlines(True))
        rows = list(reader)
        fieldnames = reader.fieldnames or []

    return rows, fieldnames


def write_csv_rows(path, fieldnames, rows):
    if sys.version_info[0] >= 3:
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames)
            w.writeheader()
            for r in rows:
                w.writerow(r)
    else:
        with open(path, "wb") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames)
            w.writeheader()
            for r in rows:
                out = {}
                for k, v in r.items():
                    if isinstance(v, unicode):  # noqa: F821
                        out[k] = v.encode("utf-8")
                    else:
                        out[k] = v
                w.writerow(out)


def fmt_hms(seconds):
    try:
        seconds = int(round(seconds))
    except Exception:
        seconds = 0
    h = seconds // 3600
    m = (seconds % 3600) // 60
    s = seconds % 60
    if h > 0:
        return "%dh%02dm%02ds" % (h, m, s)
    return "%dm%02ds" % (m, s)


def _process_one(idx, r, args, name_col, aa_col, lambda_col):
    """Worker function: validate + run lineardesign + parse output, return (idx, result_dict, duration, name, lam)."""
    seq_start = time.time()

    name = r.get(name_col, "") if name_col in r else ""
    aa_raw = r.get(aa_col, "")
    aa = clean_aa(aa_raw)

    lam = None
    lam_err = ""
    if lambda_col in r:
        try:
            lam = parse_lambda_value(r.get(lambda_col, ""))
        except Exception:
            lam_err = "Invalid lambda value '%s'" % (r.get(lambda_col, ""))
            lam = None

    if lam is None:
        lam = args.default_lam  # may still be None

    result = {
        "name": name,
        "input_aa": aa,
        "input_lambda": "" if lam is None else str(lam),
        "output_mrna": "",
        "output_structure": "",
        "output_free_energy_kcal_mol": "",
        "output_cai": "",
        "returncode": "",
        "stderr": "",
    }

    if lam_err:
        result["stderr"] = lam_err
        result["returncode"] = "NA"
    elif not aa:
        result["stderr"] = "Empty/invalid AA sequence"
        result["returncode"] = "NA"
    else:
        stdout_t, stderr_t, rc = run_lineardesign(args.exe, aa, lam=lam, cwd=args.cwd)
        parsed = parse_lineardesign_output(stdout_t)
        result.update(parsed)
        result["stderr"] = (stderr_t or "").strip()
        result["returncode"] = str(rc)

    dt = time.time() - seq_start
    return idx, result, dt, name, lam


def main():
    ap = argparse.ArgumentParser(
        description="Run ./lineardesign over a CSV of AA sequences (and per-row lambda) and write parsed outputs to CSV."
    )
    ap.add_argument("-i", "--input", required=True, help="Input CSV path (must contain AA column).")
    ap.add_argument("-o", "--output", required=True, help="Output CSV path.")
    ap.add_argument("--exe", default="./lineardesign", help="Path to lineardesign executable (default: ./lineardesign).")
    ap.add_argument("--cwd", default=None, help="Working directory to run lineardesign in (optional).")

    ap.add_argument("--name-col", default="name", help="Column name for sequence name (default: name).")
    ap.add_argument("--aa-col", default="aa", help="Column name for AA sequence (default: aa).")
    ap.add_argument("--lambda-col", default="lambda", help="Column name for per-row lambda (default: lambda).")

    ap.add_argument("--bar-width", type=int, default=30, help="Progress bar width (default: 30).")
    ap.add_argument("--quiet", action="store_true", default=False, help="Disable progress bar output.")

    ap.add_argument("--default-lambda", dest="default_lam", type=float, default=None,
                    help="If a row's lambda is blank, use this value (default: none => no --lambda arg).")

    # NEW
    ap.add_argument("--threads", type=int, default=1,
                    help="Number of worker threads (default: 1). Use >1 to parallelize subprocess calls.")

    args = ap.parse_args()

    # Validate executable
    exe_path = args.exe
    exe_full = os.path.join(args.cwd, exe_path) if (args.cwd and not os.path.isabs(exe_path)) else exe_path
    if not os.path.exists(exe_full):
        sys.stderr.write("ERROR: lineardesign executable not found at: %s\n" % exe_full)
        sys.exit(2)

    if args.threads > 1 and ThreadPoolExecutor is None:
        sys.stderr.write("ERROR: concurrent.futures not available. On Python 2.7 install it:\n")
        sys.stderr.write("  pip install futures\n")
        sys.exit(2)

    rows, in_fields = read_csv_rows(args.input)

    # Resolve columns with fallbacks
    name_col = args.name_col
    aa_col = args.aa_col
    lambda_col = args.lambda_col

    if name_col not in in_fields:
        for c in ["Name", "id", "ID", "seq_name", "sequence_name"]:
            if c in in_fields:
                name_col = c
                break

    if aa_col not in in_fields:
        for c in ["AA", "aa_sequence", "protein", "protein_sequence", "peptide", "sequence", "Sequence"]:
            if c in in_fields:
                aa_col = c
                break

    if aa_col not in in_fields:
        sys.stderr.write("ERROR: Could not find AA column. Tried '%s' and common alternatives.\n" % args.aa_col)
        sys.stderr.write("Input columns: %s\n" % (", ".join(in_fields) if in_fields else "(none)"))
        sys.exit(2)

    if lambda_col not in in_fields:
        if args.default_lam is None:
            sys.stderr.write("ERROR: Could not find lambda column '%s' in input CSV.\n" % args.lambda_col)
            sys.stderr.write("Input columns: %s\n" % (", ".join(in_fields) if in_fields else "(none)"))
            sys.stderr.write("Either add a 'lambda' column or provide --default-lambda.\n")
            sys.exit(2)

    total = len(rows)
    out_rows = [None] * total  # preserve input order

    start_all = time.time()
    durations_sum = 0.0
    durations_n = 0
    done = 0

    def print_progress(done, name, lam):
        if args.quiet:
            return
        elapsed = time.time() - start_all
        remaining = max(0, total - done)
        avg = (durations_sum / float(durations_n)) if durations_n else 0.0
        eta = remaining * avg if avg else 0.0

        t = total if total > 0 else 1
        frac = float(done) / float(t)
        filled = int(round(frac * args.bar_width))
        filled = max(0, min(args.bar_width, filled))
        bar = "=" * filled + "-" * (args.bar_width - filled)
        pct = 100.0 * frac

        name_show = (name or "")
        if len(name_show) > 24:
            name_show = name_show[:21] + "..."
        lam_show = "" if lam is None else str(lam)

        line = "[%s] %5.1f%% (%d/%d) | elapsed %s | ETA %s | lambda=%s | %s" % (
            bar, pct, done, total, fmt_hms(elapsed), fmt_hms(eta), lam_show, name_show
        )
        sys.stdout.write("\r" + line + " " * 10)
        sys.stdout.flush()

    if args.threads <= 1:
        # Original single-thread path
        for idx, r in enumerate(rows):
            i, result, dt, name, lam = _process_one(idx, r, args, name_col, aa_col, lambda_col)
            out_rows[i] = result
            durations_sum += dt
            durations_n += 1
            done += 1
            print_progress(done, name, lam)
    else:
        # Multi-threaded path
        executor = ThreadPoolExecutor(max_workers=args.threads)
        futures = []
        for idx, r in enumerate(rows):
            futures.append(executor.submit(_process_one, idx, r, args, name_col, aa_col, lambda_col))

        for fut in as_completed(futures):
            i, result, dt, name, lam = fut.result()
            out_rows[i] = result
            durations_sum += dt
            durations_n += 1
            done += 1
            print_progress(done, name, lam)

        executor.shutdown(wait=True)

    if not args.quiet:
        sys.stdout.write("\n")
        sys.stdout.flush()

    out_fields = [
        "name",
        "input_aa",
        "input_lambda",
        "output_mrna",
        "output_structure",
        "output_free_energy_kcal_mol",
        "output_cai",
        "returncode",
        "stderr",
    ]

    # filter any None (shouldn't happen) just in case
    out_rows = [r for r in out_rows if r is not None]
    write_csv_rows(args.output, out_fields, out_rows)

    if not args.quiet:
        total_elapsed = time.time() - start_all
        print("Done. Wrote: %s (total time %s)" % (args.output, fmt_hms(total_elapsed)))


if __name__ == "__main__":
    main()

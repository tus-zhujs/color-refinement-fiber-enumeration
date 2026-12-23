"""Run selected catalog inputs with the public CLI and a per-run wall-time limit."""
import argparse
import csv
import os
from pathlib import Path
import signal
import subprocess
import sys
import time
from crfiber import METHODS

ROOT = Path(__file__).resolve().parents[1]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", required=True, choices=METHODS)
    parser.add_argument("--graphs", type=Path, default=ROOT/"data/graphs")
    parser.add_argument("--output", type=Path, required=True, help="New directory for outputs and run summary")
    select = parser.add_mutually_exclusive_group(required=True)
    select.add_argument("--instance", action="append")
    select.add_argument("--group", choices=list("ABCDEFGHIJKL"))
    select.add_argument("--all", action="store_true")
    parser.add_argument("--seconds", type=float, help="Override paper limits (600/1800 s)")
    args = parser.parse_args()
    if args.seconds is not None and args.seconds <= 0:
        parser.error("--seconds must be positive")
    with (args.graphs/"index.csv").open(newline="") as f:
        files = {r["instance_id"]:args.graphs/r["file"] for r in csv.DictReader(f)}
    with (ROOT/"data/instances.csv").open(newline="") as f:
        catalog = list(csv.DictReader(f))
    rows = [r for r in catalog if (r["instance_id"] in args.instance if args.instance
            else not r["alias_of"] and (args.all or r["group"] == args.group))]
    if args.instance and {r["instance_id"] for r in rows} != set(args.instance):
        parser.error("Unknown instance ID")
    args.output.mkdir(parents=True, exist_ok=False)
    with (args.output/"summary.csv").open("w",newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["instance_id","method","status","wall_seconds","recorded_outputs","time_limit_seconds"])
        for i,r in enumerate(rows):
            iid = r["instance_id"]
            limit = args.seconds or (1800 if r["group"] in "CH" else 600)
            if iid not in files:
                writer.writerow([iid,args.method,"input_unavailable","","",limit])
                f.flush()
                continue
            dest = args.output/f"{i:04d}.g6"
            start = time.perf_counter()
            with (args.output/f"{i:04d}.log").open("w") as log:
                proc = subprocess.Popen([sys.executable,"-m","crfiber","enumerate",str(files[iid]),
                                         "--method",args.method,"--output",str(dest)],
                                        stdout=log,stderr=log,start_new_session=True)
                try:
                    status = "complete" if proc.wait(timeout=limit)==0 else "failed"
                except subprocess.TimeoutExpired:
                    status = "timeout"
                    os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait()
                except BaseException:
                    os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait()
                    raise
            elapsed = time.perf_counter()-start
            # Buffered output may lose records after interruption; count only complete lines.
            count = 0
            if dest.exists():
                with dest.open("rb") as output:
                    count = sum(line.endswith(b"\n") for line in output)
            writer.writerow([iid,args.method,status,elapsed,count,limit])
            f.flush()
            print(iid,status,count,flush=True)

if __name__ == "__main__":
    main()

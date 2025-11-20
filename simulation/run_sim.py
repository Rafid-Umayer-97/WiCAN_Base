"""Wrapper to launch the WiCAN simulation PHY and pilot in one process.

Usage::
    python simulation/run_sim.py

Override PHY parameters as needed with command-line flags; any
additional arguments are passed to ``sim_wican.py`` directly.
"""
from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys
import time


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run WiCAN pure-sim pipeline")
    parser.add_argument(
        "--sample-rate",
        type=float,
        default=125_000.0,
        help="Simulation sample rate for throttle and tone generation",
    )
    parser.add_argument(
        "--tone-d", type=float, default=20_000.0, help="Dominant tone offset (Hz)"
    )
    parser.add_argument(
        "--tone-r", type=float, default=50_000.0, help="Recessive tone offset (Hz)"
    )
    parser.add_argument(
        "--access-code", type=lambda x: int(x, 0), default=0x930B51DE, help="32-bit access code"
    )
    parser.add_argument("--noise", type=float, default=0.001, help="Channel noise voltage")
    parser.add_argument("--freq-offset", type=float, default=0.0, help="Channel frequency offset (Hz)")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    repo_root = pathlib.Path(__file__).resolve().parents[1]
    sim_path = repo_root / "simulation" / "sim_wican.py"
    pilot_path = repo_root / "app" / "runloop.py"

    sim_cmd = [
        sys.executable,
        str(sim_path),
        "--sample-rate",
        str(args.sample_rate),
        "--tone-d",
        str(args.tone_d),
        "--tone-r",
        str(args.tone_r),
        "--access-code",
        hex(args.access_code),
        "--noise",
        str(args.noise),
        "--freq-offset",
        str(args.freq_offset),
    ]

    print("[run_sim] Launching PHY simulation ...")
    sim_proc = subprocess.Popen(sim_cmd, cwd=repo_root)
    time.sleep(0.5)

    pilot_cmd = [sys.executable, str(pilot_path)]
    print("[run_sim] Starting pilot runloop (Ctrl+C to stop both)...")
    try:
        subprocess.run(pilot_cmd, check=True, cwd=repo_root)
    except KeyboardInterrupt:
        print("[run_sim] Keyboard interrupt, stopping...")
    finally:
        sim_proc.terminate()
        try:
            sim_proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            sim_proc.kill()
            sim_proc.wait()


if __name__ == "__main__":
    main()

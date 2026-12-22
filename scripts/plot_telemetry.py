#!/usr/bin/env python3
"""Plot flight telemetry CSV exported by airplane_sim."""

import argparse
import csv
import sys
from pathlib import Path


def load_csv(path: Path) -> dict[str, list[float]]:
    columns = [
        "t_s", "alt_m", "mach", "aoa_deg", "roll_deg", "pitch_deg",
        "thrust_kn", "drag_kn", "wave_drag_kn", "stall_weight",
    ]
    data: dict[str, list[float]] = {c: [] for c in columns}
    with path.open("r", newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            for c in columns:
                data[c].append(float(row[c]))
    return data


def main() -> int:
    parser = argparse.ArgumentParser(description="Plot airplane_sim telemetry CSV.")
    parser.add_argument("csv_path", type=Path, help="Path to CSV telemetry file")
    parser.add_argument("--out", type=Path, default=None, help="Save plot to image path instead of showing window")
    args = parser.parse_args()

    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("ERROR: matplotlib is required. Install it with: pip install matplotlib", file=sys.stderr)
        return 1

    if not args.csv_path.exists():
        print(f"ERROR: File not found: {args.csv_path}", file=sys.stderr)
        return 1

    d = load_csv(args.csv_path)
    t = d["t_s"]

    fig, axes = plt.subplots(2, 2, figsize=(13, 8), sharex=True)
    fig.suptitle("6-DOF Supersonic Flight Simulation Telemetry", fontsize=14, fontweight="bold")

    # 1. Altitude & Mach
    ax = axes[0, 0]
    l1 = ax.plot(t, d["alt_m"], color="#1f77b4", label="Altitude (m)")
    ax.set_ylabel("Altitude (m)", color="#1f77b4")
    ax.grid(True, alpha=0.3)
    ax2 = ax.twinx()
    l2 = ax2.plot(t, d["mach"], color="#d62728", label="Mach")
    l3 = ax2.axhline(1.0, color="#d62728", linestyle="--", alpha=0.45, label="Mach 1.0")
    ax2.set_ylabel("Mach Number", color="#d62728")
    lines = l1 + l2 + [l3]
    ax.legend(lines, [line.get_label() for line in lines], loc="upper left", fontsize=8)
    ax.set_title("Altitude & Mach Profile")

    # 2. Propulsion & Drag
    ax = axes[0, 1]
    ax.plot(t, d["thrust_kn"], color="#2ca02c", label="Thrust (kN)")
    ax.plot(t, d["drag_kn"], color="#ff7f0e", label="Total Drag (kN)")
    ax.plot(t, d["wave_drag_kn"], color="#9467bd", label="Wave Drag (kN)")
    ax.set_ylabel("Force (kN)")
    ax.set_title("Thrust, Total Drag & Transonic Wave Drag")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left", fontsize=8)

    # 3. AoA & Stall Blend Weight
    ax = axes[1, 0]
    l1 = ax.plot(t, d["aoa_deg"], color="#1f77b4", label="AoA (deg)")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Angle of Attack (deg)", color="#1f77b4")
    ax.grid(True, alpha=0.3)
    ax2 = ax.twinx()
    l2 = ax2.plot(t, d["stall_weight"], color="#e377c2", linestyle="--", label="Avg Stall Weight")
    ax2.set_ylabel("Stall Weight [0..1]", color="#e377c2")
    ax2.set_ylim(-0.05, 1.05)
    lines = l1 + l2
    ax.legend(lines, [line.get_label() for line in lines], loc="upper left", fontsize=8)
    ax.set_title("Angle of Attack & Post-Stall Blending")

    # 4. Attitude (Roll & Pitch)
    ax = axes[1, 1]
    ax.plot(t, d["roll_deg"], color="#17becf", label="Roll (deg)")
    ax.plot(t, d["pitch_deg"], color="#bcbd22", label="Pitch (deg)")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Euler Angle (deg)")
    ax.set_title("Attitude (Roll & Pitch)")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left", fontsize=8)

    fig.tight_layout()
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(args.out, dpi=150)
        print(f"Saved telemetry plot to: {args.out}")
    else:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

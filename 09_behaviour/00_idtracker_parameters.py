"""Writes the recording parameters stored in idtracker.ai trajectory files.

Usage: python3 09_behaviour/00_idtracker_parameters.py <npy_dir>
Output: data/behaviour/tracking_parameters.csv
"""
import csv
import os
import sys

import numpy as np

if len(sys.argv) != 2 or not os.path.isdir(sys.argv[1]):
    sys.exit("Usage: python3 00_idtracker_parameters.py <npy_dir>")
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "behaviour", "tracking_parameters.csv")

rows = []
for f in sorted(os.listdir(sys.argv[1])):
    if not f.endswith(".npy"):
        continue
    d = np.load(os.path.join(sys.argv[1], f), allow_pickle=True).item()
    t = d["trajectories"]
    video = d["video_paths"][0]
    rows.append({
        "file": os.path.splitext(os.path.basename(video))[0],
        "video_folder": os.path.basename(os.path.dirname(video)),
        "frames": t.shape[0],
        "animals": t.shape[1],
        "fps": d["frames_per_second"],
        "duration_s": t.shape[0] / d["frames_per_second"],
        "body_length_px": d["body_length"],
        "untracked_frac": round(float(np.isnan(t[:, 0, 0]).mean()), 4),
    })

with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print(f"Wrote {len(rows)} recordings to {out}")

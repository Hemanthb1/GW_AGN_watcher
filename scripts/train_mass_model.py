"""
Train the chirp-mass model used by run_pipeline(..., mass_model=...).

Needs lalsuite and the ligo.skymap command-line tools. Simulations are slow:
run several in parallel (different --gps-start) and train on all of them.

Examples
--------
# 1) simulations (repeat with different --outdir / --gps-start)
python scripts/train_mass_model.py simulate --n-events 20000 --outdir sims/run01 --gps-start 1000000000 --jobs 8
# 2) train on all runs
python scripts/train_mass_model.py train --sims sims/run* --model models/mchirp_v1 --n-estimators 300
"""
import argparse
import glob

from gw_agn_watcher.mass_estimation import MassEstimator, run_simulation

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
sub = p.add_subparsers(dest="cmd", required=True)

s = sub.add_parser("simulate")
s.add_argument("--n-events", type=int, required=True)
s.add_argument("--outdir", required=True)
s.add_argument("--gps-start", type=int, default=1000000000)
s.add_argument("--min-mass", type=float, default=1.2)
s.add_argument("--max-mass", type=float, default=75.0)
s.add_argument("--max-distance", type=float, default=6000.0)
s.add_argument("--snr-threshold", type=float, default=8.0)
s.add_argument("--nside", type=int, default=8)
s.add_argument("--jobs", type=int, default=1)

t = sub.add_parser("train")
t.add_argument("--sims", nargs="+", required=True)
t.add_argument("--model", required=True, help="output path without .dat")
t.add_argument("--npix", type=int, default=20)
t.add_argument("--nside", type=int, default=8)
t.add_argument("--nbins", type=int, default=240)
t.add_argument("--mchirp-max", type=float, default=120.0)
t.add_argument("--snr-threshold", type=float, default=8.0)
t.add_argument("--n-estimators", type=int, default=300)
t.add_argument("--n-jobs", type=int, default=-1)

a = p.parse_args()
if a.cmd == "simulate":
    run_simulation(a.n_events, a.outdir, a.min_mass, a.max_mass, a.max_distance,
                   a.snr_threshold, a.nside, gps_start=a.gps_start, jobs=a.jobs)
else:
    sims = sorted({d for pattern in a.sims for d in glob.glob(pattern)})
    est = MassEstimator(data_npix=a.npix, downsample_nside=a.nside)
    est.load_simulation_data(sims, snr_threshold=a.snr_threshold)
    est.train(a.model, nbins=a.nbins, mchirp_max=a.mchirp_max,
              n_estimators=a.n_estimators, n_jobs=a.n_jobs, random_state=42)

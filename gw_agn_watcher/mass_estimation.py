"""
Chirp-mass estimation from a public LVK skymap.

Written by Isaac McMahon, 2026-02-22. Based on the ordinal-classification
photo-z method of https://doi.org/10.1093/mnras/stv1567.
Integrated into gw_agn_watcher with fixes for label alignment, feature
consistency between training and prediction, and model metadata.

The model maps the low-resolution skymap (the ``data_npix`` most probable
pixels: RA, Dec, probability, DISTMU, DISTSIGMA) to a discrete probability
distribution over chirp-mass bins. Labels come from the injected masses
(``lalapps_inspinj`` applies no redshift), i.e. the chirp mass the detector
sees (detector frame).

Workflow
--------
1. ``run_simulation(...)`` once or several times (needs lalsuite and ligo.skymap
   command-line tools; slow).
2. ``est = MassEstimator(); est.load_simulation_data([...]); est.train("model")``
3. In the pipeline: ``estimate_chirp_mass(skymap_url, "model.dat")``.
"""
import os
import pickle
import shutil
import subprocess
import tempfile
from glob import glob

import numpy as np
import pandas as pd

MODEL_FORMAT_VERSION = 2


def _run(cmd):
    """Run a shell command and stop on failure (instead of continuing silently)."""
    print("$", cmd if isinstance(cmd, str) else " ".join(cmd))
    subprocess.run(cmd, shell=isinstance(cmd, str), check=True)


def _ligolw_sqlite():
    """Name of the ligolw_sqlite tool (renamed igwn_ligolw_sqlite in igwn-ligolw)."""
    for name in ("igwn_ligolw_sqlite", "ligolw_sqlite"):
        if shutil.which(name):
            return name
    raise RuntimeError("Neither igwn_ligolw_sqlite nor ligolw_sqlite is installed.")


def _downsample_dir(outdir, downsample_nside):
    return os.path.join(outdir, f"downsamples_nside{downsample_nside}")


def chirp_mass(m1, m2):
    m1, m2 = np.asarray(m1, float), np.asarray(m2, float)
    return (m1 * m2) ** 0.6 * (m1 + m2) ** -0.2


def run_simulation(n_events, outdir='simulation_output', min_mass=1.2, max_mass=75.0,
                   max_distance=6000.0, snr_threshold=8.0, downsample_nside=8,
                   gps_start=1000000000, jobs=1):
    """
    Run a set of BAYESTAR simulations to use as training data.
    See https://lscsoft.docs.ligo.org/ligo.skymap/quickstart/bayestar-injections.html

    Parameters
    ----------
    n_events : int
        Number of CBCs to inject (only those above the SNR threshold are kept).
    outdir : str
        Output directory to create (must not exist).
    min_mass, max_mass : float, optional
        Component mass range (solar masses).
    max_distance : float, optional
        Maximum luminosity distance in Mpc.
    snr_threshold : float, optional
        Network SNR threshold for detection.
    downsample_nside : int, optional
        Skymap resolution for the mass model.
    gps_start : int, optional
        Start time; use different values for different runs so IDs and times differ.
    jobs : int, optional
        Parallel jobs for bayestar-realize-coincs (localization uses OpenMP threads).
    """
    if os.path.exists(outdir):
        raise FileExistsError(f"Output directory already exists: {outdir}")
    os.makedirs(outdir)
    # Only bayestar-realize-coincs takes a jobs option. bayestar-localize-coincs
    # has none (it uses OpenMP threads; limit them with OMP_NUM_THREADS).
    # Write it as "--jobs=N": with "-j N" the value can be read as a file name.
    j = f"--jobs={jobs}" if jobs > 1 else ""

    _run(f'''lalapps_inspinj --output {outdir}/inj.xml --f-lower 25 --waveform TaylorF2threePointFivePN \
        --t-distr uniform --time-step 1 --gps-start-time {gps_start} --gps-end-time {int(gps_start + n_events)} \
        --m-distr log --min-mass1 {min_mass} --max-mass1 {max_mass} --min-mass2 {min_mass} --max-mass2 {max_mass} \
        --d-distr volume --min-distance 1 --max-distance {int(max_distance)}e3 \
        --l-distr random --i-distr uniform --enable-spin --min-spin1 0.0 --max-spin1 1.0 \
        --min-spin2 0.0 --max-spin2 1.0 --aligned --disable-milkyway''')
    _run(f'bayestar-sample-model-psd -o {outdir}/psd.xml --H1=aLIGO175MpcT1800545 '
         f'--L1=aLIGO175MpcT1800545 --V1=aLIGOAdVO4T1800545')
    _run(f'''bayestar-realize-coincs {j} -o {outdir}/coinc.xml {outdir}/inj.xml \
        --reference-psd {outdir}/psd.xml --detector H1 L1 V1 \
        --measurement-error gaussian-noise --snr-threshold 2.0 \
        --net-snr-threshold {snr_threshold} --min-triggers 2''')
    _run(f'bayestar-localize-coincs -o {outdir}/ {outdir}/coinc.xml')
    _run(f'{_ligolw_sqlite()} --preserve-ids --replace --database {outdir}/coinc.sqlite {outdir}/coinc.xml')
    _run(f'ligo-skymap-stats -o {outdir}/bayestar.tsv --database {outdir}/coinc.sqlite '
         f'{outdir}/*.fits --contour 50 90 --area 10 100')

    ds_dir = _downsample_dir(outdir, downsample_nside)
    os.mkdir(ds_dir)
    for fitsfile in sorted(glob(os.path.join(outdir, '*.fits'))):
        coinc_id = os.path.basename(fitsfile).split('.')[0]
        _run(['ligo-skymap-flatten', '--nside', str(downsample_nside), fitsfile,
              os.path.join(ds_dir, f'{coinc_id}_downsample_nside{downsample_nside}.fits.gz')])
        os.remove(fitsfile)
    print('Simulation complete:', outdir)


def _read_flat_map(path):
    import healpy as hp
    prob, _distnorm, distmu, distsig = hp.read_map(path, (0, 1, 2, 3))
    return prob, distmu, distsig


class MassEstimator:
    """
    Chirp-mass classifier.

    Parameters
    ----------
    data_npix : int, optional
        Number of most-probable pixels used as input features.
    downsample_nside : int, optional
        Skymap resolution of the model (input maps must be flattened to it).
    """

    def __init__(self, data_npix=20, downsample_nside=8):
        self.data_npix = data_npix
        self.downsample_nside = downsample_nside
        self.clf = None

    # ------------------------------------------------------------------ features
    def features(self, prob, distmu, distsig):
        """
        Feature vector used for BOTH training and prediction:
        RA, Dec, prob, DISTMU, DISTSIGMA of the ``data_npix`` most probable
        pixels with finite distance. Returns None if there are too few pixels.
        """
        import healpy as hp
        prob, distmu, distsig = map(np.asarray, (prob, distmu, distsig))
        if hp.npix2nside(len(prob)) != self.downsample_nside:
            raise ValueError(f"Skymap has NSIDE={hp.npix2nside(len(prob))}; "
                             f"the model needs NSIDE={self.downsample_nside} "
                             "(use ligo-skymap-flatten --nside).")
        finite = np.flatnonzero(np.isfinite(distmu))
        if len(finite) < self.data_npix:
            return None
        top = finite[np.argsort(prob[finite])[::-1][:self.data_npix]]
        ra, dec = hp.pix2ang(self.downsample_nside, top, lonlat=True)
        return np.concatenate((ra, dec, prob[top], distmu[top], distsig[top]))

    # ------------------------------------------------------------------ data
    @staticmethod
    def _labels_for_dir(path):
        """
        True parameters for every localized event in one simulation directory,
        keyed by coinc_event_id (the skymap file name).

        Rows are joined on IDs, never on row order: bayestar.tsv gives
        coinc_event_id -> simulation_id, and coinc.xml's sim_inspiral table
        gives simulation_id -> masses and distance.
        """
        from gwpy.table import Table
        sim = Table.read(os.path.join(path, 'coinc.xml'),
                         tablename='sim_inspiral:table').to_pandas()
        sim = sim[['simulation_id', 'mass1', 'mass2', 'distance']]
        stats = pd.read_csv(os.path.join(path, 'bayestar.tsv'), sep='\t', skiprows=1)
        stats = stats.rename(columns={'area(50)': 'area_50', 'area(90)': 'area_90'})
        keep = ['coinc_event_id', 'simulation_id', 'snr', 'distmean', 'diststd', 'area_50', 'area_90']
        det = stats[[c for c in keep if c in stats.columns]].merge(sim, on='simulation_id', how='inner')
        det = det.rename(columns={'distance': 'dist_true'})
        det['coinc_event_id'] = det['coinc_event_id'].astype(int)
        det['sim_dir'] = os.path.abspath(path)
        return det

    def load_simulation_data(self, sim_dirs, det_data_file=None, inj_data_file=None,
                             snr_threshold=8, overwrite=True):
        """
        Load simulation directories made by run_simulation as training data.

        Parameters
        ----------
        sim_dirs : list of str
            Simulation output directories.
        det_data_file, inj_data_file : str, optional
            CSV caches of the detected-event table and the injection table.
            Read if they exist; otherwise built and (if overwrite) written.
        snr_threshold : float, optional
            Network SNR cut applied to the training set.
        overwrite : bool, optional
            Write the caches when they are built.
        """
        from gwpy.table import Table

        if det_data_file and inj_data_file and os.path.exists(det_data_file) \
                and os.path.exists(inj_data_file):
            det = pd.read_csv(det_data_file)
            inj = pd.read_csv(inj_data_file)
        else:
            det = pd.concat([self._labels_for_dir(p) for p in sim_dirs], ignore_index=True)
            inj = pd.concat([Table.read(os.path.join(p, 'inj.xml'), tablename='sim_inspiral:table')
                             .to_pandas()[['mass1', 'mass2', 'distance']] for p in sim_dirs],
                            ignore_index=True)
            if overwrite and det_data_file and inj_data_file:
                det.to_csv(det_data_file, index=False)
                inj.to_csv(inj_data_file, index=False)

        lookup = {(r.sim_dir, int(r.coinc_event_id)): i for i, r in enumerate(det.itertuples())}

        X, rows, n_missing, n_small = [], [], 0, 0
        for path in sim_dirs:
            ds_dir = _downsample_dir(path, self.downsample_nside)
            files = sorted(glob(os.path.join(ds_dir, f'*_downsample_nside{self.downsample_nside}.fits*')))
            if not files:
                raise FileNotFoundError(f"No downsampled skymaps in {ds_dir}")
            for f in files:
                cid = int(os.path.basename(f).split('_')[0])
                key = (os.path.abspath(path), cid)
                if key not in lookup:
                    n_missing += 1
                    continue
                vec = self.features(*_read_flat_map(f))
                if vec is None:
                    n_small += 1
                    continue
                X.append(vec)
                rows.append(lookup[key])

        det = det.iloc[rows].reset_index(drop=True)
        X = np.array(X)
        snr_ok = (det['snr'] >= snr_threshold).to_numpy()
        self.gw_input = X[snr_ok]
        self.gw_output = chirp_mass(det['mass1'], det['mass2'])[snr_ok]
        self.train_table = det[snr_ok].reset_index(drop=True)
        self.chirp_inject = chirp_mass(inj['mass1'], inj['mass2'])
        print(f"Skymaps used: {len(rows)} (no label: {n_missing}, too few pixels: {n_small})")
        print(f"Events after SNR >= {snr_threshold}: {len(self.gw_output)}")

    # ------------------------------------------------------------------ model
    def train(self, model_path, nbins=240, mchirp_max=120., save=True, **rf_kwargs):
        """
        Train (or load, if ``model_path``.dat exists) the Random Forest classifier.

        Parameters
        ----------
        model_path : str
            Model file name without the .dat extension.
        nbins : int, optional
            Number of chirp-mass bins.
        mchirp_max : float, optional
            Upper edge of the chirp-mass grid (solar masses).
        save : bool, optional
            Save the trained model.
        rf_kwargs : dict
            Passed to RandomForestClassifier (e.g. n_estimators, random_state, n_jobs).
        """
        model_file = f'{model_path}.dat'
        if os.path.exists(model_file):
            self.load(model_file)
            print('Model loaded:', model_file)
            return

        from sklearn.ensemble import RandomForestClassifier
        edges = np.linspace(0, mchirp_max, nbins + 1)
        y = np.clip(np.digitize(self.gw_output, edges) - 1, 0, nbins - 1)  # bin index 0..nbins-1
        self.clf = RandomForestClassifier(**rf_kwargs).fit(self.gw_input, y)
        self.edges = edges
        self.midpoints = 0.5 * (edges[:-1] + edges[1:])
        print('Training complete')
        if save:
            self.save(model_file)

    def save(self, model_file):
        import sklearn
        with open(model_file, 'wb') as f:
            pickle.dump(dict(format=MODEL_FORMAT_VERSION, clf=self.clf, edges=self.edges,
                             data_npix=self.data_npix, downsample_nside=self.downsample_nside,
                             sklearn_version=sklearn.__version__), f)

    def load(self, model_file):
        import sklearn
        with open(model_file, 'rb') as f:
            m = pickle.load(f)
        if not isinstance(m, dict) or m.get('format') != MODEL_FORMAT_VERSION:
            raise ValueError("Old-format model file: retrain with this version of mass_estimation.")
        if m['sklearn_version'] != sklearn.__version__:
            print(f"⚠️ Model trained with scikit-learn {m['sklearn_version']}, "
                  f"running {sklearn.__version__}.")
        self.clf, self.edges = m['clf'], m['edges']
        self.data_npix, self.downsample_nside = m['data_npix'], m['downsample_nside']
        self.midpoints = 0.5 * (self.edges[:-1] + self.edges[1:])

    def predict_mass(self, downsample_skymap):
        """
        Chirp-mass PDF for one event.

        Parameters
        ----------
        downsample_skymap : str
            Flat skymap at the model's NSIDE (``ligo-skymap-flatten --nside``).

        Returns
        -------
        pdf : numpy.ndarray
            Probability per chirp-mass bin (sums to 1).
        midpoints : numpy.ndarray
            Bin centres in solar masses (detector frame).
        """
        vec = self.features(*_read_flat_map(downsample_skymap))
        if vec is None:
            raise ValueError("Skymap has fewer finite-distance pixels than data_npix.")
        proba = self.clf.predict_proba([vec])[0]
        pdf = np.zeros(len(self.midpoints))
        pdf[self.clf.classes_.astype(int)] = proba  # bins never seen in training stay 0
        return pdf, self.midpoints


def summarize_pdf(pdf, midpoints):
    """Median and 68% interval of a binned PDF."""
    cdf = np.cumsum(pdf) / np.sum(pdf)
    q = lambda p: float(np.interp(p, cdf, midpoints))
    return dict(mchirp_median=q(0.5), mchirp_p16=q(0.16), mchirp_p84=q(0.84),
                mchirp_mode=float(midpoints[np.argmax(pdf)]))


def estimate_chirp_mass(skymap, model_file):
    """
    Download (if a URL) and flatten an LVK skymap, then estimate its chirp mass.

    The model was trained on BAYESTAR skymaps, so use the event's BAYESTAR map
    when available; other PE maps (e.g. Bilby) are a different input distribution.

    Returns a dict with mchirp_median, mchirp_p16, mchirp_p84, mchirp_mode,
    plus 'pdf' and 'midpoints'.
    """
    from astropy.utils.data import download_file

    est = MassEstimator()
    est.load(model_file)
    if 'bayestar' not in os.path.basename(str(skymap)).lower():
        print("⚠️ Mass model was trained on BAYESTAR skymaps; this map is not "
              "BAYESTAR, so the estimate may be biased.")
    path = download_file(skymap, cache=True) if str(skymap).startswith('http') else skymap
    with tempfile.TemporaryDirectory() as tmp:
        flat = os.path.join(tmp, 'flat.fits.gz')
        _run(['ligo-skymap-flatten', '--nside', str(est.downsample_nside), path, flat])
        pdf, mid = est.predict_mass(flat)
    out = summarize_pdf(pdf, mid)
    out.update(pdf=pdf, midpoints=mid)
    return out

"""Offline tests for gw_agn_watcher.mass_estimation (no lalsuite runs needed)."""
import os

import healpy as hp
import numpy as np
import pandas as pd
import pytest

from gw_agn_watcher import mass_estimation as me

NSIDE = 8
NPIX = hp.nside2npix(NSIDE)


def _flat_map(path, peak_pix, dist):
    prob = np.full(NPIX, 1e-6)
    prob[peak_pix] = 1.0
    prob /= prob.sum()
    distmu = np.full(NPIX, float(dist))
    distsig = np.full(NPIX, 0.2 * dist)
    distnorm = np.ones(NPIX)
    hp.write_map(path, [prob, distnorm, distmu, distsig], overwrite=True, dtype=np.float64)


def test_features_shape_and_nside_check():
    est = me.MassEstimator(data_npix=5, downsample_nside=NSIDE)
    prob = np.linspace(0, 1, NPIX)
    vec = est.features(prob, np.ones(NPIX), np.ones(NPIX))
    assert vec.shape == (25,)
    assert vec[10] == pytest.approx(prob.max())  # most probable pixel first
    with pytest.raises(ValueError, match="NSIDE"):
        est.features(np.ones(12 * 16 ** 2), np.ones(12 * 16 ** 2), np.ones(12 * 16 ** 2))
    assert est.features(prob, np.full(NPIX, np.nan), np.ones(NPIX)) is None


def test_labels_follow_ids_not_file_order(tmp_path):
    """Skymaps must be paired with their own masses, whatever the glob order."""
    sim = tmp_path / "sim"
    ds = sim / f"downsamples_nside{NSIDE}"
    os.makedirs(ds)
    ids = [10, 2, 1, 33]          # alphabetical order differs from numeric order
    masses = {10: 30.0, 2: 5.0, 1: 12.0, 33: 50.0}
    for cid in ids:
        # encode the mass in the map so we can check the pairing
        _flat_map(str(ds / f"{cid}_downsample_nside{NSIDE}.fits.gz"), peak_pix=cid, dist=100 * masses[cid])

    det = pd.DataFrame({"coinc_event_id": ids, "simulation_id": range(4), "snr": [10] * 4,
                        "mass1": [masses[c] for c in ids], "mass2": [masses[c] for c in ids],
                        "sim_dir": [os.path.abspath(sim)] * 4})
    det_f, inj_f = tmp_path / "det.csv", tmp_path / "inj.csv"
    det.sample(frac=1, random_state=1).to_csv(det_f, index=False)   # shuffled rows
    det[["mass1", "mass2"]].assign(distance=1.0).to_csv(inj_f, index=False)

    est = me.MassEstimator(data_npix=3, downsample_nside=NSIDE)
    est.load_simulation_data([str(sim)], str(det_f), str(inj_f), snr_threshold=8)
    # DISTMU of the top pixel (features block 4) encodes 100 x component mass
    dist_top = est.gw_input[:, 3 * 3]
    m_from_map = dist_top / 100.0
    assert np.allclose(est.gw_output, me.chirp_mass(m_from_map, m_from_map))


def test_train_predict_roundtrip(tmp_path):
    est = me.MassEstimator(data_npix=3, downsample_nside=NSIDE)
    rng = np.random.default_rng(0)
    mc = rng.uniform(2, 60, 300)
    X = np.column_stack([rng.normal(size=(300, 9)), np.repeat(mc[:, None] * 40, 3, axis=1),
                         np.ones((300, 3))])
    est.gw_input, est.gw_output = X, mc
    model = str(tmp_path / "model")
    est.train(model, nbins=60, mchirp_max=120, n_estimators=50, random_state=0)
    assert os.path.exists(model + ".dat")

    # map for a ~30 Msun event: DISTMU = 30 * 40
    f = str(tmp_path / "evt.fits.gz")
    _flat_map(f, peak_pix=5, dist=1200)
    new = me.MassEstimator()
    new.load(model + ".dat")
    assert new.data_npix == 3 and new.downsample_nside == NSIDE
    pdf, mid = new.predict_mass(f)
    assert len(pdf) == len(mid) == 60
    assert pdf.sum() == pytest.approx(1.0)
    assert mid[1] - mid[0] == pytest.approx(2.0) and mid[0] == pytest.approx(1.0)  # true centres
    s = me.summarize_pdf(pdf, mid)
    assert 20 < s["mchirp_median"] < 40
    assert s["mchirp_p16"] <= s["mchirp_median"] <= s["mchirp_p84"]


def test_old_model_format_rejected(tmp_path):
    import pickle
    f = tmp_path / "old.dat"
    pickle.dump(object(), open(f, "wb"))
    with pytest.raises(ValueError, match="Old-format"):
        me.MassEstimator().load(str(f))

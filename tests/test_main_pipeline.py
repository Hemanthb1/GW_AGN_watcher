import numpy as np
import pandas as pd
import pytest

from gw_agn_watcher import (
    classifiers,
    detections,
    divide,
    extinction,
    findminclust,
    mainquery,
    main_pipeline,
    match_milliquas,
    radecligo,
    redshift,
)

MJD_OBS = 60000.0
EVENT = "S000001"


def _patch_pipeline(monkeypatch, tmp_path, *, alerce_empty=False, milliquas_empty=False,
                    tap_up=True):
    """Replace every external step of run_pipeline with a small fake.

    The pipeline calls each step as ``module.function(...)``, so the fakes are
    patched onto the step modules, not onto ``main_pipeline`` itself.
    """
    monkeypatch.chdir(tmp_path)  # the pipeline writes CSV files to the cwd

    skymap1 = pd.DataFrame({"meanra": [10.0, 20.0], "meandec": [-5.0, 15.0]})
    monkeypatch.setattr(
        radecligo, "radecligo",
        lambda url: ("skymap", skymap1, np.array([10.0]), np.array([-5.0]), MJD_OBS, EVENT),
    )
    monkeypatch.setattr(findminclust, "find_min_clusters", lambda df: 2)
    monkeypatch.setattr(divide, "dividemap", lambda num, df: (pd.DataFrame({"meanra": [10.0]}), "kmeans"))
    # no network in tests: pretend the ALeRCE TAP service is up
    monkeypatch.setattr(main_pipeline, "check_alerce_tap", lambda: tap_up)

    sources = pd.DataFrame() if alerce_empty else pd.DataFrame(
        {"oid": ["a1", "a2"], "meanra": [10.0, 20.0], "meandec": [-5.0, 15.0]}
    )
    monkeypatch.setattr(mainquery, "query_alerce_clusters", lambda df, mjd, ra, dec: sources)

    matched = sources.iloc[0:0] if milliquas_empty else sources
    monkeypatch.setattr(
        match_milliquas, "match_with_milliquas", lambda df, agn, event_name="unknown": matched
    )

    monkeypatch.setattr(redshift, "compute_distance_redshift", lambda url: "res")
    monkeypatch.setattr(
        redshift, "filter_agn_by_redshift",
        lambda nagn, res: {
            "final_1sigma": nagn.iloc[:1],
            "final_2sigma": nagn,
            "final_ksigma": nagn,
        },
    )
    monkeypatch.setattr(
        classifiers, "query_classifiers",
        lambda df: pd.DataFrame({"oid": ["a1", "a2"], "class_name": ["AGN", "SN"]}),
    )
    monkeypatch.setattr(
        detections, "query_detections",
        lambda df: pd.DataFrame({"oid": ["a1", "a2"], "mjd": [60001.0, 60002.0]}),
    )
    # run_pipeline reloads `extinction`, which would undo the patch below
    monkeypatch.setattr(main_pipeline.importlib, "reload", lambda module: module)
    monkeypatch.setattr(
        extinction, "compute_lat_extinction",
        lambda df, apply_cuts=True: (pd.DataFrame({"gal_A_g": [0.1, 0.2]}), df),
    )

    milliquas = tmp_path / "milliquas.csv"
    pd.DataFrame({"ra": [10.0], "dec": [-5.0]}).to_csv(milliquas, index=False)
    return str(milliquas)


def test_run_pipeline_success_returns_five_values(monkeypatch, tmp_path):
    milliquas = _patch_pipeline(monkeypatch, tmp_path)

    result = main_pipeline.run_pipeline("https://mock_url", milliquas)

    assert len(result) == 5
    candidates, ra, dec, url, mjd_obs = result
    assert sorted(candidates["oid"]) == ["a1", "a2"]
    assert mjd_obs == MJD_OBS
    assert "oid=a1" in url and "oid=a2" in url


def test_run_pipeline_stops_early_when_alerce_has_no_sources(monkeypatch, tmp_path):
    milliquas = _patch_pipeline(monkeypatch, tmp_path, alerce_empty=True)

    result = main_pipeline.run_pipeline("https://mock_url", milliquas)

    assert len(result) == 5  # same shape as the success path
    candidates, _, _, url, mjd_obs = result
    assert candidates.empty
    assert url is None
    assert mjd_obs == MJD_OBS


def test_run_pipeline_stops_early_when_no_milliquas_match(monkeypatch, tmp_path):
    milliquas = _patch_pipeline(monkeypatch, tmp_path, milliquas_empty=True)

    result = main_pipeline.run_pipeline("https://mock_url", milliquas)

    assert len(result) == 5
    candidates, _, _, url, _ = result
    assert candidates.empty
    assert url is None


def test_run_pipeline_invalid_sigma_cut_falls_back_to_2sigma(monkeypatch, tmp_path):
    milliquas = _patch_pipeline(monkeypatch, tmp_path)

    result = main_pipeline.run_pipeline("https://mock_url", milliquas, sigma_cut="bogus")

    assert len(result[0]) == 2  # the 2sigma sample, not the 1sigma one

def test_run_pipeline_stops_early_when_tap_is_down(monkeypatch, tmp_path):
    milliquas = _patch_pipeline(monkeypatch, tmp_path, tap_up=False)

    def _should_not_be_called(*args, **kwargs):
        raise AssertionError("query_alerce_clusters called while TAP is down")

    monkeypatch.setattr(mainquery, "query_alerce_clusters", _should_not_be_called)

    result = main_pipeline.run_pipeline("https://mock_url", milliquas)

    assert len(result) == 5
    candidates, _, _, url, mjd_obs = result
    assert candidates.empty
    assert url is None
    assert mjd_obs == MJD_OBS


def test_run_pipeline_adds_chirp_mass_columns(monkeypatch, tmp_path):
    milliquas = _patch_pipeline(monkeypatch, tmp_path)
    seen = {}

    def fake_estimate(url, model):
        seen["url"], seen["model"] = url, model
        return {"mchirp_median": 30.0, "mchirp_p16": 25.0, "mchirp_p84": 36.0}

    monkeypatch.setattr(main_pipeline.mass_estimation, "estimate_chirp_mass", fake_estimate)
    candidates, *_ = main_pipeline.run_pipeline(
        "https://mock_url", milliquas, mass_model="m.dat",
        mass_skymap_url="https://mock/bayestar.multiorder.fits")

    assert seen == {"url": "https://mock/bayestar.multiorder.fits", "model": "m.dat"}
    assert (candidates["mchirp_median"] == 30.0).all()
    assert {"mchirp_p16", "mchirp_p84"} <= set(candidates.columns)


def test_run_pipeline_mass_failure_does_not_stop_search(monkeypatch, tmp_path):
    milliquas = _patch_pipeline(monkeypatch, tmp_path)

    def broken(url, model):
        raise RuntimeError("no model")

    monkeypatch.setattr(main_pipeline.mass_estimation, "estimate_chirp_mass", broken)
    candidates, *_ = main_pipeline.run_pipeline("https://mock_url", milliquas, mass_model="m.dat")
    assert sorted(candidates["oid"]) == ["a1", "a2"]
    assert "mchirp_median" not in candidates.columns

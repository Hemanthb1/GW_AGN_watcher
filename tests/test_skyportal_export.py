import numpy as np
import pandas as pd
import pytest

from gw_agn_watcher import skyportal_export as sp


@pytest.fixture
def candidates():
    return pd.DataFrame(
        {
            "oid": ["ZTF24aaaaaaa", "ZTF24bbbbbbb"],
            "meanra": [10.5, 200.25],
            "meandec": [-5.0, 33.1],
            "z": [0.31, np.nan],
            "agn": ["J0042-0500", "J1321+3306"],
            "agnsep": [0.0005, 0.0002],  # degrees
            "class_name": ["AGN", "SN"],
            "classifier_name": ["stamp_classifier", "lc_classifier"],
            "probability": [0.9, 0.7],
            "ndet": [12, 5],
            "firstmjd": [60250.5, 60251.0],
            "event_id": ["S250101a", "S250101a"],
        }
    )


@pytest.fixture
def detections():
    return pd.DataFrame(
        {
            "oid": ["ZTF24aaaaaaa", "ZTF24aaaaaaa", "ZTF24aaaaaaa"],
            "mjd": [60250.5, 60251.5, 60252.5],
            "magpsf": [19.1, 19.3, np.nan],
            "sigmapsf": [0.05, 0.06, 0.07],
            "fid": [1, 2, 3],
        }
    )


class FakeResponse:
    def __init__(self, status_code=200, body=None, headers=None, json_error=False):
        self.status_code = status_code
        self._body = body if body is not None else {"status": "success", "data": {}}
        self.headers = headers or {}
        self._json_error = json_error

    def json(self):
        if self._json_error:
            raise ValueError("not JSON")  # like nginx's HTML 429 page
        return self._body


class FakeSession:
    """Stands in for requests.Session and records every call."""

    calls = []
    fail_paths = ()
    fail_message = "bad request"
    queue = []  # responses to return first, in order (e.g. a 429)

    def __init__(self):
        self.headers = {}

    def request(self, method, url, json=None, timeout=None):
        FakeSession.calls.append(
            {"method": method, "url": url, "json": json, "headers": dict(self.headers)}
        )
        if FakeSession.queue:
            return FakeSession.queue.pop(0)
        if any(url.endswith(p) for p in FakeSession.fail_paths):
            return FakeResponse(400, {"status": "error", "message": FakeSession.fail_message})
        return FakeResponse()


@pytest.fixture(autouse=True)
def fake_session(monkeypatch):
    FakeSession.calls = []
    FakeSession.fail_paths = ()
    FakeSession.fail_message = "bad request"
    FakeSession.queue = []
    monkeypatch.setattr(sp.requests, "Session", FakeSession)


@pytest.fixture(autouse=True)
def sleeps(monkeypatch):
    """Record waits instead of sleeping, so tests stay fast."""
    recorded = []
    monkeypatch.setattr(sp.time, "sleep", recorded.append)
    return recorded


def test_source_payload_with_redshift(candidates):
    payload = sp.build_source_payload(candidates.iloc[0], group_ids=[3])
    assert payload == {
        "id": "ZTF24aaaaaaa",
        "ra": 10.5,
        "dec": -5.0,
        "redshift": 0.31,
        "redshift_origin": "Milliquas (nearest AGN match)",
        "group_ids": [3],
    }


def test_source_payload_omits_nan_redshift(candidates):
    payload = sp.build_source_payload(candidates.iloc[1])
    assert "redshift" not in payload
    assert "redshift_origin" not in payload
    assert "group_ids" not in payload


def test_annotation_converts_separation_to_arcsec(candidates):
    payload = sp.build_annotation_payload(candidates.iloc[0])
    assert payload["origin"] == "gw_agn_watcher_S250101a"
    assert payload["data"]["agn_separation_arcsec"] == pytest.approx(1.8)
    assert payload["data"]["gw_event"] == "S250101a"
    assert payload["data"]["milliquas_agn"] == "J0042-0500"


def test_annotation_uses_event_id_argument_when_no_column(candidates):
    row = candidates.drop(columns=["event_id"]).iloc[0]
    payload = sp.build_annotation_payload(row, event_id="S999")
    assert payload["data"]["gw_event"] == "S999"


def test_annotation_values_are_json_safe(candidates):
    import json

    payload = sp.build_annotation_payload(candidates.iloc[0])
    json.dumps(payload)  # numpy scalars would raise here


def test_classification_applies_class_map(candidates):
    row = candidates.iloc[0]
    payload = sp.build_classification_payload(row, taxonomy_id=7, class_map={"AGN": "AGN"})
    assert payload["classification"] == "AGN"
    assert payload["taxonomy_id"] == 7
    assert payload["ml"] is True
    assert payload["probability"] == 0.9
    # class not in the map is skipped
    assert sp.build_classification_payload(candidates.iloc[1], 7, class_map={"AGN": "AGN"}) is None


def test_photometry_maps_filters_and_drops_missing(detections):
    payload = sp.build_photometry_payload("ZTF24aaaaaaa", detections, instrument_id=1)
    assert payload["filter"] == ["ztfg", "ztfr"]  # NaN magnitude row dropped
    assert payload["mag"] == [19.1, 19.3]
    assert payload["magsys"] == "ab"
    assert sp.build_photometry_payload("unknown", detections, instrument_id=1) is None


def test_missing_required_column_raises(candidates):
    with pytest.raises(ValueError, match="meandec"):
        sp.export_candidates(candidates.drop(columns=["meandec"]), "https://x", "t")


def test_detections_need_instrument_id(candidates, detections):
    with pytest.raises(ValueError, match="instrument_id"):
        sp.export_candidates(candidates, "https://x", "t", detections=detections)


def test_dry_run_sends_nothing(candidates):
    report = sp.export_candidates(candidates, "https://x", "t", dry_run=True)
    assert FakeSession.calls == []
    assert set(report["status"]) == {"dry_run"}
    assert list(report["step"].unique()) == ["source", "annotation"]


def test_live_run_posts_to_expected_endpoints(candidates, detections):
    report = sp.export_candidates(
        candidates.iloc[[0]],
        "https://skyportal.example.org/",
        "secret",
        group_ids=[3],
        taxonomy_id=7,
        class_map={"AGN": "AGN"},
        detections=detections,
        instrument_id=1,
        dry_run=False,
    )
    urls = [c["url"] for c in FakeSession.calls]
    assert urls == [
        "https://skyportal.example.org/api/sources",
        "https://skyportal.example.org/api/sources/ZTF24aaaaaaa/annotations",
        "https://skyportal.example.org/api/classification",
        "https://skyportal.example.org/api/photometry",
    ]
    assert all(c["headers"]["Authorization"] == "token secret" for c in FakeSession.calls)
    assert [c["method"] for c in FakeSession.calls] == ["POST", "POST", "POST", "PUT"]
    assert set(report["status"]) == {"ok"}


def test_source_failure_skips_dependent_steps(candidates):
    FakeSession.fail_paths = ("/api/sources",)
    report = sp.export_candidates(candidates.iloc[[0]], "https://x", "t", dry_run=False)
    assert list(report["step"]) == ["source", "annotation"]
    assert list(report["status"]) == ["error", "skipped"]
    assert "bad request" in report.loc[0, "message"]
    assert len(FakeSession.calls) == 1  # annotation was never attempted


def test_annotation_origin_is_per_event_and_sanitized():
    assert sp.annotation_origin("S250101a") == "gw_agn_watcher_S250101a"
    assert sp.annotation_origin("S25 0101/files!") == "gw_agn_watcher_S25_0101_files"
    assert sp.annotation_origin(None) == "gw_agn_watcher"


def test_duplicate_annotation_is_reported_as_exists(candidates):
    FakeSession.fail_paths = ("/annotations",)
    FakeSession.fail_message = 'duplicate key value violates unique constraint "annotations_obj_id_origin_key"'
    report = sp.export_candidates(candidates.iloc[[0]], "https://x", "t", dry_run=False)
    assert list(report["status"]) == ["ok", "exists"]


def test_other_annotation_errors_stay_errors(candidates):
    FakeSession.fail_paths = ("/annotations",)
    FakeSession.fail_message = "Cannot find one or more groups with IDs: [3]."
    report = sp.export_candidates(candidates.iloc[[0]], "https://x", "t", dry_run=False)
    assert list(report["status"]) == ["ok", "error"]


def test_zero_coordinates_are_valid_but_nan_and_inf_are_skipped():
    df = pd.DataFrame(
        {
            "oid": ["zero", "nan", "inf"],
            "meanra": [0.0, np.nan, np.inf],
            "meandec": [0.0, 5.0, 5.0],
        }
    )
    report = sp.export_candidates(df, "https://x", "t", dry_run=True)
    by_oid = report.groupby("oid")["status"].first().to_dict()
    assert by_oid == {"zero": "dry_run", "nan": "skipped", "inf": "skipped"}


def test_duplicate_oid_rows_are_posted_once(candidates):
    doubled = pd.concat([candidates.iloc[[0]], candidates.iloc[[0]]], ignore_index=True)
    sp.export_candidates(doubled, "https://x", "t", dry_run=False)
    assert [c["url"] for c in FakeSession.calls].count("https://x/api/sources") == 1


# ---------------------------------------------------------------- rate limiting
def _rate_limited(**kwargs):
    return FakeResponse(429, json_error=True, **kwargs)


def test_429_is_retried_then_succeeds(candidates, sleeps):
    FakeSession.queue = [_rate_limited(), _rate_limited()]
    report = sp.export_candidates(candidates.iloc[[0]], "https://x", "t", dry_run=False, min_interval=0)
    assert report.loc[report["step"] == "source", "status"].item() == "ok"
    assert len(FakeSession.calls) == 2 + 2  # source: 3 tries (2x429) ... plus annotation
    assert sleeps[:2] == [1.0, 2.0]  # exponential backoff without Retry-After


def test_retry_after_header_is_honoured_and_capped(candidates, sleeps):
    FakeSession.queue = [_rate_limited(headers={"Retry-After": "3"}),
                         _rate_limited(headers={"Retry-After": "999"})]
    sp.export_candidates(candidates.iloc[[0]], "https://x", "t", dry_run=False, min_interval=0)
    assert sleeps[:2] == [3.0, sp.RETRY_MAX_SECONDS]


def test_429_gives_up_after_max_retries(candidates):
    FakeSession.queue = [_rate_limited() for _ in range(10)]
    report = sp.export_candidates(
        candidates.iloc[[0]], "https://x", "t", dry_run=False, min_interval=0, max_retries=2
    )
    assert len(FakeSession.calls) == 3  # first try + 2 retries
    assert list(report["status"]) == ["error", "skipped"]
    assert "gave up after 2 retries" in report.loc[0, "message"]


def test_other_errors_are_not_retried(candidates, sleeps):
    FakeSession.fail_paths = ("/api/sources",)
    sp.export_candidates(candidates.iloc[[0]], "https://x", "t", dry_run=False, min_interval=0)
    assert len(FakeSession.calls) == 1
    assert sleeps == []


def test_requests_are_spaced_by_min_interval(candidates, sleeps):
    sp.export_candidates(candidates, "https://x", "t", dry_run=False, min_interval=0.5)
    n_requests = len(FakeSession.calls)
    assert n_requests == 4  # source + annotation for two candidates
    assert len(sleeps) == n_requests - 1  # none before the first request
    assert all(0 < wait <= 0.5 for wait in sleeps)


def test_no_pacing_when_disabled_or_dry_run(candidates, sleeps):
    sp.export_candidates(candidates, "https://x", "t", dry_run=False, min_interval=0)
    sp.export_candidates(candidates, "https://x", "t", dry_run=True)
    assert sleeps == []

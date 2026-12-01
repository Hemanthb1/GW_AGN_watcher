"""
Export gw_agn_watcher candidates to a SkyPortal instance.

The candidate table returned by ``main_pipeline.run_pipeline`` is turned into
SkyPortal *sources*. Each candidate is saved with:

* a source (``POST /api/sources``): id, position, and the redshift of the
  matched Milliquas AGN;
* an annotation (``POST /api/sources/<id>/annotations``) carrying the GW event
  and the pipeline's match information;
* optionally a classification (``POST /api/classification``) and, if a
  detections table is supplied, photometry (``POST /api/photometry``).

Nothing is sent unless ``dry_run=False``. The request payloads follow the
SkyPortal API models (``extra="forbid"``: unknown keys are rejected), and the
authentication header is ``Authorization: token <token>``.

Rate limits
-----------
Requests are spaced by ``min_interval`` seconds and retried on HTTP 429 (see
``DEFAULT_MIN_INTERVAL`` and ``DEFAULT_MAX_RETRIES``).

Re-running the export
---------------------
* Sources: ``POST /api/sources`` updates an existing object, so re-posting is safe.
* Annotations: SkyPortal allows one annotation per (source, origin). The origin
  therefore includes the GW event name, so the same source can be annotated for
  several events. Re-posting the same event reports status ``exists``.
* Photometry: sent with ``PUT``, which updates or uploads and resolves
  duplicates (``POST`` fails when a point already exists).
* Classifications: SkyPortal has no uniqueness rule for these, so every run adds
  another classification. Post them once per source.

Deployment-specific IDs (``group_ids``, ``instrument_id``, ``taxonomy_id``)
differ between SkyPortal instances and are therefore arguments, not defaults.
"""

import re
import time

import numpy as np
import pandas as pd
import requests

REQUIRED_COLUMNS = ("oid", "meanra", "meandec")

# ZTF filter ids used by ALeRCE -> SkyPortal bandpass names
ZTF_FID_TO_FILTER = {1: "ztfg", 2: "ztfr", 3: "ztfi"}

ANNOTATION_ORIGIN = "gw_agn_watcher"

# SkyPortal's nginx allows 5 requests/second (burst 10) by default and answers
# HTTP 429 beyond that. Requests are spaced out, and a 429 is retried after
# waiting (the Retry-After header if sent, else 1 s doubling up to 30 s).
DEFAULT_MIN_INTERVAL = 0.25
DEFAULT_MAX_RETRIES = 5
RETRY_BASE_SECONDS = 1.0
RETRY_MAX_SECONDS = 30.0


def _clean(value):
    """Return a JSON-safe Python scalar, or None for missing values."""
    if value is None:
        return None
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating, float)):
        return None if np.isnan(value) else float(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, str):
        return value
    try:
        if pd.isna(value):
            return None
    except (TypeError, ValueError):
        pass
    return value


def _get(row, column):
    return _clean(row[column]) if column in row.index else None


def _is_finite(value):
    """True for a real, finite number (0.0 is valid: RA or Dec can be zero)."""
    return value is not None and bool(np.isfinite(value))


def _check_columns(candidates):
    missing = [c for c in REQUIRED_COLUMNS if c not in candidates.columns]
    if missing:
        raise ValueError(
            f"candidates is missing required column(s) {missing}; "
            f"expected at least {list(REQUIRED_COLUMNS)}"
        )


def build_source_payload(row, group_ids=None):
    """Payload for ``POST /api/sources`` from one candidate row."""
    payload = {
        "id": str(row["oid"]),
        "ra": float(row["meanra"]),
        "dec": float(row["meandec"]),
    }
    z = _get(row, "z")
    if z is not None:
        payload["redshift"] = z
        # z is the redshift of the nearest Milliquas AGN, not of the transient
        # itself, and Milliquas does not say whether it is spectroscopic.
        payload["redshift_origin"] = "Milliquas (nearest AGN match)"
    if group_ids:
        payload["group_ids"] = list(group_ids)
    return payload


def annotation_origin(event):
    """Annotation origin for a GW event.

    SkyPortal requires the origin to start with a word character and keeps one
    annotation per (source, origin), so the event name is appended, with any
    other characters replaced by underscores.
    """
    if event is None:
        return ANNOTATION_ORIGIN
    suffix = re.sub(r"\W+", "_", str(event)).strip("_")
    return f"{ANNOTATION_ORIGIN}_{suffix}" if suffix else ANNOTATION_ORIGIN


def build_annotation_payload(row, event_id=None, group_ids=None):
    """Payload for ``POST /api/sources/<oid>/annotations``."""
    data = {}
    event = _get(row, "event_id") or event_id
    if event is not None:
        data["gw_event"] = event
    agn = _get(row, "agn")
    if agn is not None:
        data["milliquas_agn"] = agn
    sep = _get(row, "agnsep")
    if sep is not None:
        data["agn_separation_arcsec"] = sep * 3600.0  # agnsep is in degrees
    for column, key in (
        ("class_name", "alerce_class"),
        ("classifier_name", "alerce_classifier"),
        ("probability", "alerce_probability"),
        ("ndet", "ndet"),
        ("firstmjd", "first_detection_mjd"),
    ):
        value = _get(row, column)
        if value is not None:
            data[key] = value
    payload = {"origin": annotation_origin(event), "data": data}
    if group_ids:
        payload["group_ids"] = list(group_ids)
    return payload


def build_classification_payload(row, taxonomy_id, class_map=None, group_ids=None):
    """Payload for ``POST /api/classification``, or None if not applicable.

    SkyPortal only accepts class names that exist in the chosen taxonomy, so
    ``class_map`` maps ALeRCE class names to names in your taxonomy. Classes
    absent from ``class_map`` are skipped when a map is given.
    """
    name = _get(row, "class_name")
    if name is None:
        return None
    if class_map is not None:
        if name not in class_map:
            return None
        name = class_map[name]
    payload = {
        "obj_id": str(row["oid"]),
        "classification": name,
        "taxonomy_id": int(taxonomy_id),
        "origin": f"ALeRCE {_get(row, 'classifier_name') or 'classifier'}",
        "ml": True,
    }
    probability = _get(row, "probability")
    if probability is not None:
        payload["probability"] = probability
    if group_ids:
        payload["group_ids"] = list(group_ids)
    return payload


def build_photometry_payload(oid, detections, instrument_id, group_ids=None):
    """Payload for ``POST /api/photometry`` from a detections table.

    ``detections`` needs columns ``oid, mjd, magpsf, sigmapsf, fid``. Returns
    None when there are no usable detections for ``oid``.
    """
    needed = {"oid", "mjd", "magpsf", "sigmapsf", "fid"}
    if not needed.issubset(detections.columns):
        raise ValueError(f"detections is missing column(s) {sorted(needed - set(detections.columns))}")
    sub = detections[detections["oid"] == oid].dropna(subset=["mjd", "magpsf", "sigmapsf"])
    sub = sub[sub["fid"].isin(ZTF_FID_TO_FILTER)]
    if sub.empty:
        return None
    payload = {
        "obj_id": str(oid),
        "instrument_id": int(instrument_id),
        "mjd": [float(x) for x in sub["mjd"]],
        "mag": [float(x) for x in sub["magpsf"]],
        "magerr": [float(x) for x in sub["sigmapsf"]],
        "filter": [ZTF_FID_TO_FILTER[int(f)] for f in sub["fid"]],
        "magsys": "ab",
        "origin": ANNOTATION_ORIGIN,
    }
    if group_ids:
        payload["group_ids"] = list(group_ids)
    return payload


def _is_duplicate_error(message):
    text = str(message).lower()
    return any(k in text for k in ("duplicate", "unique", "already exists"))


def _retry_wait(response, attempt):
    """Seconds to wait before retrying a 429: Retry-After if usable, else backoff."""
    try:
        header = float(response.headers.get("Retry-After"))
        if header >= 0:
            return min(header, RETRY_MAX_SECONDS)
    except (TypeError, ValueError, AttributeError):
        pass
    return min(RETRY_BASE_SECONDS * (2 ** attempt), RETRY_MAX_SECONDS)


def _send_request(session, base_url, path, payload, timeout, method="POST",
                  max_retries=DEFAULT_MAX_RETRIES):
    """Send a request and return (status, message).

    SkyPortal replies ``{"status": "success"|"error", "message": ...}``.
    ``status`` is ``ok``, ``exists`` (the server reports a duplicate) or ``error``.
    HTTP 429 (rate limited) is retried up to ``max_retries`` times: the server
    rejects such a request before processing it, so retrying is safe.
    """
    for attempt in range(max_retries + 1):
        try:
            response = session.request(method, f"{base_url}{path}", json=payload, timeout=timeout)
        except requests.RequestException as exc:
            return "error", f"request failed: {exc}"
        if response.status_code == 429:
            if attempt == max_retries:
                return "error", f"HTTP 429: rate limited, gave up after {max_retries} retries"
            time.sleep(_retry_wait(response, attempt))
            continue
        break
    try:
        body = response.json()
    except ValueError:
        return "error", f"HTTP {response.status_code}: non-JSON response"
    if response.status_code == 200 and body.get("status") == "success":
        return "ok", "ok"
    message = f"HTTP {response.status_code}: {body.get('message', body)}"
    return ("exists" if _is_duplicate_error(message) else "error"), message


def export_candidates(
    candidates,
    url,
    token,
    group_ids=None,
    event_id=None,
    taxonomy_id=None,
    class_map=None,
    detections=None,
    instrument_id=None,
    dry_run=True,
    timeout=30,
    min_interval=DEFAULT_MIN_INTERVAL,
    max_retries=DEFAULT_MAX_RETRIES,
):
    """Save candidates to SkyPortal and return a per-candidate report.

    Parameters
    ----------
    candidates : pandas.DataFrame
        Candidate table from ``run_pipeline`` (needs ``oid, meanra, meandec``).
    url : str
        Base URL of the SkyPortal instance, e.g. ``https://skyportal.example.org``.
    token : str
        SkyPortal API token with the "Upload data" permission.
    group_ids : list of int, optional
        Groups to save to. If omitted, SkyPortal uses all of the token's groups.
    event_id : str, optional
        GW event name, used when the table has no ``event_id`` column.
    taxonomy_id, class_map : optional
        Post ALeRCE classes as classifications. Requires ``taxonomy_id``.
    detections, instrument_id : optional
        Post photometry. Requires both (``instrument_id`` is the ZTF instrument
        in your SkyPortal instance).
    dry_run : bool
        If True (default), build payloads but send nothing.
    min_interval : float
        Minimum seconds between requests (default 0.25, i.e. at most 4 per second,
        under SkyPortal's default limit of 5 per second). Use 0 to disable.
    max_retries : int
        How many times to retry a request answered with HTTP 429 (default 5).

    Returns
    -------
    pandas.DataFrame
        One row per candidate and step with columns ``oid, step, status, message``.
        ``status`` is ``dry_run``, ``ok``, ``exists``, ``error`` or ``skipped``.
    """
    _check_columns(candidates)
    if detections is not None and instrument_id is None:
        raise ValueError("instrument_id is required when detections are provided")
    base_url = url.rstrip("/")

    session = requests.Session()
    session.headers.update({"Authorization": f"token {token}"})

    records = []

    def record(oid, step, status, message=""):
        records.append({"oid": oid, "step": step, "status": status, "message": message})

    last_request = [float("-inf")]  # time of the previous request, for pacing

    def send(oid, step, path, payload, method="POST"):
        """Send one payload; return the recorded status."""
        if payload is None:
            status, message = "skipped", "nothing to send"
        elif dry_run:
            status, message = "dry_run", "payload built, not sent"
        else:
            wait = min_interval - (time.monotonic() - last_request[0])
            if wait > 0:
                time.sleep(wait)
            status, message = _send_request(
                session, base_url, path, payload, timeout, method, max_retries
            )
            last_request[0] = time.monotonic()
        record(oid, step, status, message)
        return status

    # One row per object: a second row would only duplicate every request.
    candidates = candidates.drop_duplicates(subset="oid", keep="first")

    for _, row in candidates.iterrows():
        oid = str(row["oid"])
        if not (_is_finite(_get(row, "meanra")) and _is_finite(_get(row, "meandec"))):
            record(oid, "source", "skipped", "missing or non-finite coordinates")
            continue
        source_status = send(oid, "source", "/api/sources", build_source_payload(row, group_ids))
        if source_status == "error":
            # The other steps need the source to exist.
            for step in ("annotation", "classification", "photometry"):
                if step == "classification" and taxonomy_id is None:
                    continue
                if step == "photometry" and detections is None:
                    continue
                record(oid, step, "skipped", "source could not be saved")
            continue
        send(
            oid,
            "annotation",
            f"/api/sources/{oid}/annotations",
            build_annotation_payload(row, event_id, group_ids),
        )
        if taxonomy_id is not None:
            send(
                oid,
                "classification",
                "/api/classification",
                build_classification_payload(row, taxonomy_id, class_map, group_ids),
            )
        if detections is not None:
            send(
                oid,
                "photometry",
                "/api/photometry",
                build_photometry_payload(oid, detections, instrument_id, group_ids),
                method="PUT",
            )

    return pd.DataFrame(records, columns=["oid", "step", "status", "message"])

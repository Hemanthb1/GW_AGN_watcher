# gw_agn_watcher/db.py
"""
Access to the ALeRCE ZTF database through its public TAP service.

Replaces the old psycopg2 connection, which fetched credentials from
alercebroker/usecases on GitHub. TAP needs no credentials.

Queries must be ADQL:
  - prefix tables with the schema:  ztf.object, ztf.probability, ztf.detection, ...
  - q3c_poly_query(ra, dec, ARRAY[...])  ->
        1 = CONTAINS(POINT('ICRS', meanra, meandec), POLYGON('ICRS', ra1, dec1, ...))
  - q3c_radial_query(ra, dec, ra0, dec0, r) ->
        1 = CONTAINS(POINT('ICRS', meanra, meandec), CIRCLE('ICRS', ra0, dec0, r))
  - LIMIT n  ->  SELECT TOP n ...
"""
import logging
import os
import time

import pandas as pd
import pyvo
from pyvo.dal import DALServiceError

log = logging.getLogger(__name__)

ALERCE_TAP_URL = os.environ.get("ALERCE_TAP_URL", "https://tap.alerce.online/tap")

_RETRYABLE = ("502", "503", "504", "timed out", "Timeout", "Connection")
_service = None


def get_alerce_tap(url=ALERCE_TAP_URL):
    """Return a (cached) pyvo TAPService for ALeRCE."""
    global _service
    if _service is None or _service.baseurl != url:
        _service = pyvo.dal.TAPService(url)
    return _service


def tap_query(adql, maxrec=None, use_async=False, tries=5, wait=20, service=None):
    """
    Run an ADQL query and return a pandas DataFrame.

    Retries with exponential backoff on 502/503/504 and connection errors.
    Use use_async=True for large or slow queries.
    """
    svc = service or get_alerce_tap()
    for attempt in range(1, tries + 1):
        try:
            if use_async:
                res = svc.run_async(adql, maxrec=maxrec)
            else:
                res = svc.search(adql, maxrec=maxrec)
            if getattr(res, "query_status", None) == "OVERFLOW":
                log.warning("TAP result truncated at %d rows (server MAXREC); "
                            "split the query or raise maxrec.", len(res))
            return res.to_table().to_pandas()
        except DALServiceError as e:
            msg = str(e)
            if attempt < tries and any(code in msg for code in _RETRYABLE):
                log.warning("ALeRCE TAP unavailable (%s); retry %d/%d in %ds",
                            msg[:80], attempt, tries - 1, wait)
                time.sleep(wait)
                wait = min(wait * 2, 300)
                continue
            raise


def check_alerce_tap():
    """Quick health check; returns True if the service answers."""
    try:
        tap_query("SELECT TOP 1 oid FROM ztf.object", tries=2, wait=5)
        return True
    except Exception as e:  # noqa: BLE001
        log.error("ALeRCE TAP health check failed: %s", e)
        return False


# ---- helpers for queries the pipeline builds ----

def polygon_to_adql(ra, dec, ndp=6):
    """Vertex list for ADQL POLYGON; drops a repeated closing vertex."""
    pts = [(float(r), float(d)) for r, d in zip(ra, dec)]
    if len(pts) > 1 and abs(pts[0][0] - pts[-1][0]) < 1e-12 and abs(pts[0][1] - pts[-1][1]) < 1e-12:
        pts = pts[:-1]
    return ", ".join(f"{r:.{ndp}f}, {d:.{ndp}f}" for r, d in pts)


def oid_chunks(oids, size=2000):
    """Yield lists of at most `size` oids, to keep IN (...) lists short."""
    oids = list(oids)
    for i in range(0, len(oids), size):
        yield oids[i:i + size]


def oid_list(oids):
    """'oid1','oid2',... for an IN clause."""
    return ",".join(f"'{o}'" for o in oids)


def tap_query_oids(template, oids, size=2000, **kw):
    """
    Run `template` (containing {oids}) over oids in chunks and concatenate.

    Example:
        tap_query_oids("SELECT oid, ndet FROM ztf.object WHERE oid IN ({oids})", cand.index)
    """
    frames = [tap_query(template.format(oids=oid_list(chunk)), **kw)
              for chunk in oid_chunks(oids, size)]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

# query_detections.py
"""
Module: query_detections
Purpose: Query ALeRCE (TAP/ADQL) detection and PS1 data for a given list of oids,
         applying sgscore, distance, and DRB cuts.
"""

import pandas as pd

from .db import tap_query, oid_chunks, oid_list


def query_detections(stamplc, batch_size=2000):
    """
    Query detections and PS1 matches for a given set of object IDs (oids).

    Parameters
    ----------
    stamplc : pandas.DataFrame
        DataFrame containing an 'oid' column with object IDs.
    batch_size : int, optional
        Number of OIDs per query (default 2,000).

    Returns
    -------
    detections : pandas.DataFrame
        Filtered detections joined with PS1 metadata, one row per oid.
    """

    if stamplc.empty:
        print("⚠️ No oids provided — returning empty DataFrame.")
        return pd.DataFrame()

    frames = []
    for chunk in oid_chunks(stamplc["oid"].unique(), batch_size):
        query = f"""
            SELECT det.oid, det.drb, det.fid,
                   det.mjd, det.magpsf, det.sigmapsf,
                   det.has_stamp,
                   ps1.sgscore1, ps1.distpsnr1
            FROM ztf.detection AS det
            JOIN ztf.ps1_ztf AS ps1 ON det.oid = ps1.oid
            WHERE det.oid IN ({oid_list(chunk)})
              AND (ps1.sgscore1 < 0.5 OR ps1.distpsnr1 > 1)
              AND det.drb > 0.5
        """
        frames.append(tap_query(query, use_async=True))

    detections = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

    if detections.empty:
        print("⚠️ No detections passed the PS1/DRB cuts.")
        return detections

    # Drop duplicate OIDs to keep one per source
    detections = detections.drop_duplicates(subset="oid", keep="first")

    print(f"✅ Retrieved {len(detections)} detections after filtering.")
    return detections

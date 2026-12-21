# query_classifiers.py
import math

import pandas as pd

from .db import tap_query


def query_classifiers(new_df, batch_size=10000):
    """
    Query ALeRCE (TAP/ADQL) for both stamp_classifier and lc_classifier results,
    filter high-probability sources, and merge them into one DataFrame.

    Parameters
    ----------
    new_df : pd.DataFrame
        DataFrame with 'oid' (or index = 'oid') to query.
    batch_size : int, optional
        Number of OIDs per batch (default 2,000; long IN lists are slow or
        rejected over TAP).

    Returns
    -------
    candidates : pd.DataFrame
        Combined SN/AGN/QSO/Blazar/SLSN sources with probabilities.
    """

    if 'oid' in new_df.columns:
        n = new_df.set_index('oid')
    else:
        n = new_df

    total_oids = n.shape[0]
    if total_oids == 0:
        print("⚠️ No OIDs to query. Returning empty DataFrame.")
        return pd.DataFrame()

    n_batches = math.ceil(total_oids / batch_size)
    stamp_frames = []
    lc_frames = []

    print(f"🔍 Running {n_batches} batch(es) for {total_oids} OIDs (batch_size={batch_size})...")

    for i in range(n_batches):
        batch_oids = n.index[i * batch_size:(i + 1) * batch_size]
        oids_str = ",".join(f"'{oid}'" for oid in batch_oids)

        # --- Stamp classifier query ---
        # Same selection as the old SQL: its GROUP BY included probability and
        # class_name, so the HAVING SUM(...) acted per row, i.e. it kept rows
        # where the SN or AGN probability alone is > 0.5.
        query_stamp = f"""
            SELECT o.oid, o.meanra, o.meandec, o.firstmjd, o.ndet,
                   p.probability, p.class_name, p.classifier_name
            FROM ztf.object AS o
            JOIN ztf.probability AS p ON o.oid = p.oid
            WHERE o.oid IN ({oids_str})
              AND p.classifier_name = 'stamp_classifier'
              AND p.class_name IN ('SN', 'AGN')
              AND p.probability > 0.5
        """
        sn = tap_query(query_stamp)
        stamp_frames.append(sn)

        # --- Light-curve classifier query ---
        query_lc = f"""
            SELECT o.oid, o.meanra, o.meandec, o.firstmjd, o.ndet,
                   p.probability, p.class_name, p.classifier_name
            FROM ztf.object AS o
            JOIN ztf.probability AS p ON o.oid = p.oid
            WHERE o.oid IN ({oids_str})
              AND p.classifier_name = 'lc_classifier'
              AND p.class_name IN ('AGN', 'QSO', 'Blazar', 'SLSN', 'SNII', 'SNIbc', 'SNIa')
              AND p.ranking = 1
        """
        sn1 = tap_query(query_lc)
        lc_frames.append(sn1)

        print(f"✅ Batch {i+1}/{n_batches}: stamp={sn.shape[0]}, lc={sn1.shape[0]}")

    stamp_class = pd.concat(stamp_frames, ignore_index=True)
    lc_class = pd.concat(lc_frames, ignore_index=True)

    # Drop duplicates and filter high-probability
    stamp_class = stamp_class.drop_duplicates(subset='oid')
    lc_class = lc_class.drop_duplicates(subset='oid')
    lc_class = lc_class.groupby('oid').filter(lambda g: g['probability'].sum() > 0.5)

    # Combine results
    unique_to_lc = lc_class[~lc_class['oid'].isin(stamp_class['oid'])]
    candidates = pd.concat([stamp_class, unique_to_lc], ignore_index=True)

    print(f"\n🏁 Final combined sample: {candidates.shape[0]} objects.")
    return candidates

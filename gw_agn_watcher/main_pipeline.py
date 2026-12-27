import warnings
warnings.filterwarnings("ignore")
import os
import pandas as pd
import matplotlib.pyplot as plt
import importlib

from . import radecligo, findminclust, divide, mainquery, match_milliquas
from . import redshift, classifiers, detections, extinction
from .db import check_alerce_tap
from . import mass_estimation


def run_pipeline(skymap_url, milliquas_csv, sigma_cut="2sigma", mass_model=None, mass_skymap_url=None):
    """
    Run the GW-AGN crossmatching pipeline for one LVK skymap.

    Returns
    -------
    tuple
        ``(candidates, ra_deg, dec_deg, viewer_url, mjd_obs)``. The same five
        values are returned on every exit path; when the search ends early
        (no sources, no AGN match, nothing passing a cut) ``candidates`` holds
        whatever was left at that stage (possibly empty) and ``viewer_url`` is
        ``None``.

    Parameters
    ----------
    mass_model : str, optional
        Path to a trained chirp-mass model (``mass_estimation``). If given, the
        event's chirp mass is estimated and added to the final candidates as
        ``mchirp_median``, ``mchirp_p16``, ``mchirp_p84``.
    mass_skymap_url : str, optional
        Skymap for the mass estimate (default: ``skymap_url``). The model is
        trained on BAYESTAR maps, so pass the event's BAYESTAR map when the
        search uses another one (e.g. Bilby).
    """
    print("🚀 Starting GW–AGN crossmatching pipeline...")
    print(f"🔗 Skymap: {skymap_url}")
    print(f"📂 Milliquas catalog: {milliquas_csv}\n")

    # --- Step 1: Download and process skymap ---
    skymap, skymap1, ra_deg, dec_deg, mjd_obs, event_name = radecligo.radecligo(skymap_url)
    print(f"✅ Loaded skymap '{event_name}' with {len(skymap1)} pixels in 90% region.\n")

    # --- Step 1b (optional): chirp-mass estimate from the skymap ---
    mass = None
    if mass_model:
        try:
            mass = mass_estimation.estimate_chirp_mass(mass_skymap_url or skymap_url, mass_model)
            print(f"✅ Chirp mass (detector frame): {mass['mchirp_median']:.1f} "
                  f"[{mass['mchirp_p16']:.1f}, {mass['mchirp_p84']:.1f}] Msun (68%).\n")
        except Exception as e:
            print(f"⚠️ Chirp-mass estimate failed: {e}\n")

    # --- Step 2: Find clusters in the skymap ---
    num = findminclust.find_min_clusters(skymap1)
    df_out, kmeans = divide.dividemap(num, skymap1)
    print(f"✅ Divided into {len(df_out)} clusters (k={num}).\n")

    # --- Step 3: Query ALeRCE clusters (TAP) ---
    if not check_alerce_tap():
        print("⚠️ ALeRCE TAP service is not responding — stopping early.")
        return pd.DataFrame(), ra_deg, dec_deg, None, mjd_obs
    new_df = mainquery.query_alerce_clusters(df_out, mjd_obs, ra_deg, dec_deg)
    print(f"✅ Queried ALeRCE: {len(new_df)} sources retrieved from cluster regions.\n")

    if new_df.empty:
        print("⚠️ No ALeRCE sources found near GW localization — stopping early.")
        return pd.DataFrame(), ra_deg, dec_deg, None, mjd_obs

    # --- Step 4: Match with Milliquas ---
    agn = pd.read_csv(milliquas_csv)
    nagn = match_milliquas.match_with_milliquas(new_df, agn, event_name=event_name)
    print(f"✅ Matched with Milliquas: {len(nagn)} candidate AGNs after spatial crossmatch.\n")

    if nagn.empty:
        print("⚠️ No Milliquas matches found — stopping early.")
        return nagn, ra_deg, dec_deg, None, mjd_obs

    # --- Step 5: Redshift filtering ---
    res = redshift.compute_distance_redshift(skymap_url)
    res1 = redshift.filter_agn_by_redshift(nagn, res)
    res1["final_2sigma"].to_csv("redshift.csv", index=False)
  
    valid_keys = {
        "1sigma": "final_1sigma",
        "2sigma": "final_2sigma",
        "ksigma": "final_ksigma"
    }

    # Validate user choice
    if sigma_cut not in valid_keys:
        print(f"⚠️ Invalid sigma_cut='{sigma_cut}'. Defaulting to '2sigma'.")
        sigma_cut = "2sigma"

    sigma_key = valid_keys[sigma_cut]  # e.g. "final_2sigma"

    # --- Handle dictionary outputs properly ---
    if isinstance(res1, dict) and sigma_key in res1:
        df_final = pd.DataFrame(res1[sigma_key])
    else:
        print(f"⚠️ Redshift filtering returned no '{sigma_key}' data.")
        return pd.DataFrame(), ra_deg, dec_deg, None, mjd_obs

    if df_final.empty:
        print(f"⚠️ No AGNs passed the {sigma_cut} redshift cut — stopping early.")
        return df_final, ra_deg, dec_deg, None, mjd_obs

    df_final.to_csv(f"redshift_{sigma_cut}.csv", index=False)
    print(f"✅ Redshift filtering complete: {len(df_final)} objects remain within {sigma_cut} distance.\n")
    # --- Step 6: Query classifiers and detections ---
    cand = classifiers.query_classifiers(res1["final_2sigma"])
    print(f"✅ Classifiers queried: {len(cand)} objects classified (stamp/lc).\n")

    cand.to_csv("classifiers.csv", index=False)

    det = detections.query_detections(cand)
    print(f"✅ Detections queried: {len(det)} rows retrieved from database.\n")

    # --- Step 7: Merge and compute extinction ---
    final1 = pd.merge(cand, det, on=["oid"], how="inner")
    final1["event_id"] = event_name
    final1.to_csv("final1.csv", index=False)
    print(f"✅ Merged classifiers + detections: {len(final1)} objects.\n")

    if final1.empty:
        print("⚠️ No valid objects for extinction step — stopping early.")
        return final1, ra_deg, dec_deg, None, mjd_obs

    importlib.reload(extinction)
    dust, candidates = extinction.compute_lat_extinction(final1, apply_cuts=True)
    print(f"✅ Extinction computed for {len(dust)} sources.")
    print(f"✅ {len(candidates)} sources remain after sky-plane & dust cuts.\n")

    if candidates.empty:
        print("⚠️ No candidates remain after extinction filtering. Returning empty set.")
        return candidates, ra_deg, dec_deg, None, mjd_obs

    candidates = candidates.rename(columns={"oid_x": "oid"})
    final_cand = pd.merge(candidates, nagn, on='oid', suffixes=('', '_drop'))
    final_cand = final_cand[[c for c in final_cand.columns if not c.endswith('_drop')]]

    # --- Step 8: Generate ALeRCE viewer URL ---
    suffix = "&count=true&page=1&perPage=1000&sortDesc=true&selectedClassifier=stamp_classifier"
    url = "https://alerce.online/?" + "&".join(f"oid={i}" for i in final_cand.oid) + suffix
    print(f"🔗 Final ALeRCE viewer link generated.\n")

    if mass is not None:
        for k in ("mchirp_median", "mchirp_p16", "mchirp_p84"):
            final_cand[k] = mass[k]

    print("🏁 Pipeline completed successfully.")
    return final_cand, ra_deg, dec_deg, url, mjd_obs

import warnings

import alphashape
import ligo.skymap.plot  # noqa: F401  (registers 'astro hours mollweide')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .db import tap_query, polygon_to_adql

warnings.simplefilter(action='ignore', category=UserWarning)


def query_alerce_clusters(skymap_df, time, ra, dec, ndays=200, alpha=0.01):
    """
    Divide the sky map into alpha-shape polygons by cluster label,
    query ALeRCE (TAP/ADQL) for objects inside each polygon and
    within [time, time+ndays].
    """
    frames = []
    n_clusters = len(skymap_df['cluster_label'].unique())

    mjd_first = int(time)
    mjd_last = int(time) + ndays

    fig = plt.figure()
    ax = fig.add_subplot(111, projection='astro hours mollweide')

    for i in range(n_clusters):
        cluster_data = skymap_df[skymap_df['cluster_label'] == i]
        points_2d = list(zip(cluster_data['meanra'].to_numpy(),
                             cluster_data['meandec'].to_numpy()))
        alpha_shape = alphashape.alphashape(points_2d, alpha)

        if alpha_shape.geom_type != 'Polygon':
            print(f"⚠️ Cluster {i}: alpha shape is {alpha_shape.geom_type}, skipped")
            continue

        print("querying cluster:", i)
        x = np.array(alpha_shape.exterior.coords.xy[0])
        y = np.array(alpha_shape.exterior.coords.xy[1])
        ax.plot(x, y, linewidth=1, transform=ax.get_transform('world'), color='green')

        query = f"""
            SELECT oid, meanra, meandec, firstmjd, stellar, ndet
            FROM ztf.object
            WHERE 1 = CONTAINS(POINT('ICRS', meanra, meandec),
                               POLYGON('ICRS', {polygon_to_adql(x, y)}))
              AND firstmjd BETWEEN {mjd_first} AND {mjd_last}
        """

        try:
            results = tap_query(query)
            frames.append(results)
            ax.scatter(results['meanra'], results['meandec'], s=1, alpha=0.1, color='y',
                       transform=ax.get_transform('world'))
        except Exception as e:
            print(f"⚠️ Query failed for cluster {i}: {e}")

    plt.show()
    plt.close()

    if not frames:
        return pd.DataFrame()
    # a source can fall inside two neighbouring cluster polygons
    return pd.concat(frames, ignore_index=True).drop_duplicates(subset='oid')


if __name__ == "__main__":
    print("Module loaded: define your skymap and run "
          "query_alerce_clusters(skymap_df, time, ra, dec)")

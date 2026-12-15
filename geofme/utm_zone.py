'''
determine the UTM zone from the mean longitude/latitude of the data points
of the InSAR/GNSS/leveling datasets that are given in longitude/latitude
(degree), so that the zone does not need to be set by hand

all data files (InSAR, GNSS, leveling) have the same first two columns:
column1 (lon [deg]) and column2 (lat [deg])
'''

import numpy as np
import utm


def get_utm_zone_from_data(home, data_use):
    '''
    determine the UTM zone from the mean longitude/latitude of all data
    points of the datasets listed in data_use

    IN:
        home: Home directory
        data_use: filenames of datasets [insar_list, gnss_list, level_list],
                  each entry is a list of filenames or None
    OUT:
        mean_lat: mean latitude (degree) of all data points
        mean_lon: mean longitude (degree) of all data points
        zone_num: UTM zone number of the mean data coordinate
        zone_letter: UTM zone letter of the mean data coordinate
    '''
    lons = []
    lats = []
    for data_list in data_use:
        if data_list is None:
            continue
        for filename in data_list:
            xy = np.genfromtxt(home + '/' + str(filename), usecols=(0, 1))
            xy = np.atleast_2d(xy)
            lons.append(xy[:, 0])
            lats.append(xy[:, 1])

    if not lons:
        raise ValueError('insar_data, gnss_data and level_data are all None, '
                         'no data to determine the UTM zone from')

    mean_lon = np.nanmean(np.concatenate(lons))
    mean_lat = np.nanmean(np.concatenate(lats))
    _, _, zone_num, zone_letter = utm.from_latlon(mean_lat, mean_lon)
    return mean_lat, mean_lon, zone_num, zone_letter

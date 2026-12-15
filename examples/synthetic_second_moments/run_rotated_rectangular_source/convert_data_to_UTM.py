'''
Python3 script

Convert the Event01 InSAR data files of
run_Event01_one_rotated_rectangular_source_i from WGS84 longitude/latitude
(degree) to UTM coordinates (easting/northing in km), so that the data
point positions are given as spatial rectangular coordinates following the
data format of run_simulatedEQ_a_rhombus_source_synthetic_case0708:

    column1(x[km])  column2(y[km]) column3(z[km]) column4(east vector)
    column5(north vector) column6(up vector) column7(los disp.[m])

The UTM zone is determined from the mean coordinate of all data points
(utm_zone.py in the shared source code), exactly as
posterior_single_rotated_rectangular_source_i does internally, so that the
converted data files give the same Green's functions as the lon/lat
version.
'''

import numpy as np
import utm

# input data files of run_Event01_one_rotated_rectangular_source_i
# (column1(lon[deg]) column2(lat[deg]) column3(z[km]) column4(east vector)
#  column5(north vector) column6(up vector) column7(los disp.[m]))
src_dir = '../run_Event01_one_rotated_rectangular_source_i'
files_in  = ['AT27_data_LON_LAT.txt', 'DT107_data_LON_LAT.txt']
# output data files (UTM coordinates, same column layout as the rhombus
# synthetic case, only columns 1-2 differ: x[km] y[km] instead of lon/lat)
files_out = ['AT27_data_UTM.txt', 'DT107_data_UTM.txt']

# determine the UTM zone from the mean coordinate of all data points
lons, lats = [], []
for fname in files_in:
    xy = np.genfromtxt(src_dir + '/' + fname, usecols=(0, 1))
    lons.append(xy[:, 0])
    lats.append(xy[:, 1])
mean_lon = np.nanmean(np.concatenate(lons))
mean_lat = np.nanmean(np.concatenate(lats))
_, _, zone_num, zone_letter = utm.from_latlon(mean_lat, mean_lon)
print('mean data coordinate: lat %.4f, lon %.4f -> UTM zone %d%s'
      % (mean_lat, mean_lon, zone_num, zone_letter))

for fname_in, fname_out in zip(files_in, files_out):
    data = np.genfromtxt(src_dir + '/' + fname_in)
    lon  = data[:, 0]
    lat  = data[:, 1]

    x_km = np.zeros_like(lon)
    y_km = np.zeros_like(lat)
    for i in range(lon.size):
        e, n, _, _ = utm.from_latlon(lat[i], lon[i],
                                     force_zone_number=zone_num,
                                     force_zone_letter=zone_letter)
        x_km[i] = e / 1000.0
        y_km[i] = n / 1000.0

    out = np.column_stack([x_km, y_km, data[:, 2:]])
    # 6 decimal places in km = mm precision, keeps the numerical difference
    # from the in-situ conversion of the lon/lat version negligible
    np.savetxt(fname_out, out, fmt='%.6f %.6f %.4f %.4f %.4f %.4f %.6f')
    print('%s -> %s: %d data points, x %.3f-%.3f km, y %.3f-%.3f km'
          % (fname_in, fname_out, data.shape[0],
             x_km.min(), x_km.max(), y_km.min(), y_km.max()))

# fault center of run_Event01_one_rotated_rectangular_source_i
# (74.241 E, 39.198 N) in the same UTM zone, for the parameter bounds
e, n, _, _ = utm.from_latlon(39.198, 74.241,
                             force_zone_number=zone_num,
                             force_zone_letter=zone_letter)
print('fault center (74.241 E, 39.198 N) -> x_east %.6f km, y_north %.6f km'
      % (e / 1000.0, n / 1000.0))

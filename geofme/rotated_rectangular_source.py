'''
Rotated rectangular source: a rectangular fault plane whose long side can be
rotated within the fault plane (new inversion method), initiated by
Guoguang Wei, 26/11/2026

The inversion object is still a rectangular fault plane, but the rectangle
is parameterized by
- length_short: length of the short side (km)
- delta:        non-negative difference between the long and short sides
                (km), so that the long side = length_short + delta and the
                long side is never shorter than the short side
- theta:        angle (degree) from the strike direction to the long-side
                direction, measured on the fault plane, counter-clockwise
                as viewed from the hanging wall toward the footwall
                (0 deg = long side along strike, positive = long side
                rotated toward up-dip), in [-90, 90]

theta = 0 and delta = length - width gives exactly the geometry of
makemesh_rectangular_source of geometry.py (the posterior value is then
identical to posterior_multi_rectangular_sources_i of posteriors.py for the
same model).

This is a NEW file: no existing source code file is modified. The posterior
functions reuse the rectangular Green's functions of foward_model.py and the
data/moment/likelihood helpers of posteriors.py (imported, not modified).

Two posterior functions are defined, following the same naming convention
as the rhombus source in posteriors.py:
- posterior_single_rotated_rectangular_source:   data point positions are
  given in UTM coordinates (easting/northing in km), like
  posterior_single_rhombus_source of run_simulatedEQ_a_rhombus_source_synthetic_case0708;
- posterior_single_rotated_rectangular_source_i: data point positions are
  given in WGS84 longitude/latitude (degree), converted to UTM (km) inside
  the function, like posterior_single_rhombus_source_i.
'''

import numpy as np


def makemesh_rotated_rectangular_source(x_east, y_north, centri_depth, strike, dip, length_short, delta, theta):
    """
    Create a rotated rectangular fault plane geometry.

    The rectangle is centered at K (x_east, y_north, centri_depth) and has:
    - long side length_long = length_short + delta (delta >= 0), along the
      direction obtained by rotating the strike direction by theta on the
      fault plane (counter-clockwise as viewed from the hanging wall toward
      the footwall);
    - short side length_short, perpendicular to the long side on the fault
      plane (equal to the down-dip direction when theta = 0).

    theta = 0 gives the same geometry as makemesh_rectangular_source of
    geometry.py with length = length_long and width = length_short.

    Parameters
    ----------
    x_east : float
        East coordinate of the rectangle center K (km, UTM)
    y_north : float
        North coordinate of the rectangle center K (km, UTM)
    centri_depth : float
        Depth of the rectangle center K (km, positive downward)
    strike : float
        Strike angle in degrees (clockwise from North)
    dip : float
        Dip angle in degrees
    length_short : float
        Length of the short side (km)
    delta : float
        Non-negative increment (km); long side = length_short + delta
    theta : float
        Angle in degrees from the strike direction to the long-side
        direction, counter-clockwise as viewed from the hanging wall toward
        the footwall (range [-90, 90])

    Returns
    -------
    p : ndarray (4, 1)
        Flattened east coordinates of the 4 vertices [P1, P2, P4, P3]
    q : ndarray (4, 1)
        Flattened north coordinates of the 4 vertices [P1, P2, P4, P3]
    r : ndarray (4, 1)
        Flattened depth (negative up) coordinates [P1, P2, P4, P3]
    trired : ndarray (1, 4)
        Connectivity of the single rectangular patch: [0, 1, 3, 2] = quad
        [P1, P2, P3, P4] in cyclic order (P1 top-left, P2 bottom-left,
        P3 bottom-right, P4 top-right when theta = 0); the Green's function
        routines decompose the quad into triangles P1P2P3 and P1P3P4
    xfault : ndarray (2, 2)
        2x2 array of east coordinates, same layout as
        makemesh_rectangular_source: [0,0]=P1, [0,1]=P4, [1,0]=P2, [1,1]=P3
    yfault : ndarray (2, 2)
        2x2 array of north coordinates, same layout as xfault
    zfault : ndarray (2, 2)
        2x2 array of depth coordinates, same layout as xfault
    """
    from math import pi, sin, cos
    import numpy as np

    # convert angles to radians
    S = strike * pi / 180.0
    D = dip * pi / 180.0
    T = theta * pi / 180.0

    # rectangle center K
    X0 = x_east
    Y0 = y_north
    Z0 = -centri_depth

    # ---- unit vectors on the fault plane ----
    # strike direction (horizontal unit vector)
    strike_dx = sin(S)
    strike_dy = cos(S)
    strike_dz = 0.0

    # up-dip direction (3D unit vector, from K towards the ground surface)
    updip_dx = -cos(S) * cos(D)
    updip_dy =  sin(S) * cos(D)
    updip_dz =  sin(D)

    # long-side direction: strike rotated by theta on the fault plane
    long_dx = cos(T) * strike_dx + sin(T) * updip_dx
    long_dy = cos(T) * strike_dy + sin(T) * updip_dy
    long_dz = cos(T) * strike_dz + sin(T) * updip_dz

    # short-side direction: perpendicular to the long side on the fault
    # plane, equal to the down-dip direction when theta = 0
    short_dx = sin(T) * strike_dx - cos(T) * updip_dx
    short_dy = sin(T) * strike_dy - cos(T) * updip_dy
    short_dz = sin(T) * strike_dz - cos(T) * updip_dz

    length_long = length_short + delta
    hl = 0.5 * length_long   # half of the long side
    hw = 0.5 * length_short  # half of the short side

    # ---- four corners in cyclic order around the rectangle ----
    # P1 = K - hl*long - hw*short  (top-left when theta = 0)
    X1 = X0 - hl * long_dx - hw * short_dx
    Y1 = Y0 - hl * long_dy - hw * short_dy
    Z1 = Z0 - hl * long_dz - hw * short_dz

    # P2 = K - hl*long + hw*short  (bottom-left when theta = 0)
    X2 = X0 - hl * long_dx + hw * short_dx
    Y2 = Y0 - hl * long_dy + hw * short_dy
    Z2 = Z0 - hl * long_dz + hw * short_dz

    # P3 = K + hl*long + hw*short  (bottom-right when theta = 0)
    X3 = X0 + hl * long_dx + hw * short_dx
    Y3 = Y0 + hl * long_dy + hw * short_dy
    Z3 = Z0 + hl * long_dz + hw * short_dz

    # P4 = K + hl*long - hw*short  (top-right when theta = 0)
    X4 = X0 + hl * long_dx - hw * short_dx
    Y4 = Y0 + hl * long_dy - hw * short_dy
    Z4 = Z0 + hl * long_dz - hw * short_dz

    # ---- store in 2x2 arrays (same layout as makemesh_rectangular_source) ----
    xfault = np.zeros((2, 2))
    yfault = np.zeros((2, 2))
    zfault = np.zeros((2, 2))

    xfault[0, 0] = X1
    xfault[0, 1] = X4
    xfault[1, 0] = X2
    xfault[1, 1] = X3

    yfault[0, 0] = Y1
    yfault[0, 1] = Y4
    yfault[1, 0] = Y2
    yfault[1, 1] = Y3

    zfault[0, 0] = Z1
    zfault[0, 1] = Z4
    zfault[1, 0] = Z2
    zfault[1, 1] = Z3

    # ---- flatten coordinates (column-major via .T, matching
    #      makemesh_rectangular_source): order P1, P2, P4, P3 ----
    p = (xfault.T).reshape(-1, 1)
    q = (yfault.T).reshape(-1, 1)
    r = (zfault.T).reshape(-1, 1)

    # ---- connectivity of the single rectangular patch ----
    # quad [P1, P2, P3, P4] in cyclic order; the Green's function routines
    # decompose it into triangles P1P2P3 and P1P3P4 (diagonal P1P3)
    trired = np.zeros((1, 4), dtype=int)
    trired[0, :] = [0, 1, 3, 2]

    return p, q, r, trired, xfault, yfault, zfault


def posterior_single_rotated_rectangular_source_i(model, home, data_use, data_cov, Mw_prior, green_flag, green_store, store_id, nu, velo_file, zone_num, zone_letter):
    '''
    This designs a posterior function for source parameters of a single
    rotated rectangular source.

    The fault plane is a rectangle whose long side forms an angle theta with
    the strike direction on the fault plane:
    - The long side has length length_long = length_short + delta with
      delta >= 0, so the long side is never shorter than the short side.
    - theta is measured counter-clockwise from the strike direction to the
      long-side direction as viewed from the hanging wall toward the
      footwall (0 deg = long side along strike, 90 deg = long side along
      up-dip), in [-90, 90].

    Data point positions are given in WGS84 longitude/latitude (degree);
    model[0] and model[1] are the longitude and latitude (degree) of the
    rectangle center. Both are converted to UTM coordinates (km) with the
    zone determined from the mean coordinate of all data points before
    Green's functions are calculated.

    The likelihood part follows posterior_multi_rectangular_sources_i of
    posteriors.py for one source (rectangular Green's functions of
    foward_model.py, rake-parallel component only for the uniform slip),
    except that for all data types the actual rake is passed to the Green's
    function and the rake-parallel column is used (equivalent to computing
    at rake = 0 and combining the strike/dip columns with cos(rake)/sin(rake)),
    and sigma = 10**model[sigma_index] is used consistently for InSAR, GNSS
    and leveling data.

    IN:
        model: source parameters of a rotated rectangular source
               model[0]  = lon_east      (degree)
               model[1]  = lat_north     (degree)
               model[2]  = centri_depth  (km)
               model[3]  = strike        (degree)
               model[4]  = dip           (degree)
               model[5]  = length_short  (km), length of the short side
               model[6]  = delta         (km), non-negative increment,
                             length of the long side = length_short + delta
               model[7]  = theta         (degree), angle from the strike
                             direction to the long-side direction on the
                             fault plane, in [-90, 90]
               model[8]  = rake          (degree)
               model[9]  = slip          (m)
               model[10:] = sigma parameters for each dataset
        home: Home directory
        data_use: filenames of datasets
        data_cov: covariance matrix files of datasets (or None)
        Mw_prior: a moment magnitude prior
        green_flag: decide which way to calculate Green's function
        green_store: where the Green's function is stored
        store_id: id of the Green's function store
        nu: Poisson's ratio
        velo_file: the velocity structure file
        zone_num: UTM zone number used to convert lon/lat into UTM (km)
        zone_letter: UTM zone letter used to convert lon/lat into UTM (km)
    OUT:
        a value of the posterior function for source parameters given observations
    '''
    from math import radians
    import math
    import numpy as np
    import utm

    from foward_model import grn_fun_InSAR_rect_cutde
    from foward_model import grn_fun_InSAR_rect_store
    from foward_model import grn_fun_GNSS_rect_cutde
    from foward_model import grn_fun_GNSS_rect_store
    from foward_model import grn_fun_level_rect_cutde
    from foward_model import grn_fun_level_rect_store

    # data/moment/likelihood helpers of the shared source code
    # (imported, NOT modified)
    from posteriors import get_InSAR_LOS_data
    from posteriors import get_static_GNSS_disp
    from posteriors import get_static_level
    from posteriors import calc_moment_rect
    from posteriors import likelinew
    from posteriors import convert_to_utm_with_specified_zone

    # get source parameters of the rotated rectangular fault plane
    lon_east     = model[0]
    lat_north    = model[1]
    # convert the fault center from lon/lat to UTM and keep the unit as km
    x_east, y_north, _, _ = utm.from_latlon(lat_north, lon_east,
                                            force_zone_number=zone_num,
                                            force_zone_letter=zone_letter)
    x_east       = x_east/1000
    y_north      = y_north/1000
    centri_depth = model[2]
    strike       = model[3]
    dip          = model[4]
    length_short = model[5]
    delta        = model[6]
    theta        = model[7]
    rake         = model[8]   # unit is degree
    slip         = model[9]
    slip         = slip.reshape(1, 1)  # 1D to 2D array

    if velo_file is None:
        velo_file_ = velo_file
    else:
        velo_file_ = home + '/' + velo_file

    # global parameters
    log_posterior_value = 0
    sigma_index = 10  # sigma parameters begin from index 10

    # first, we need check if the fault geometry is reasonable
    # the short side must be positive and delta must be non-negative, so
    # that the long side is never shorter than the short side
    if length_short <= 0 or delta < 0:
        log_posterior_value = -9e15
        return log_posterior_value  # this geometry is not reasonable

    # the topmost vertex must not be above the Earth's surface; its depth
    # deviation from the center K is at most
    # 0.5*sin(dip)*(long_side*|sin(theta)| + short_side*|cos(theta)|)
    length_long = length_short + delta
    dh = 0.5*np.sin(radians(dip))*(length_long*np.abs(np.sin(radians(theta)))
                                   + length_short*np.abs(np.cos(radians(theta))))
    if dh > centri_depth:
        log_posterior_value = -9e15
        return log_posterior_value  # this geometry is not reasonable

    else:  # otherwise, we can model the fault geometry
        p, q, r, trired, xfau, yfau, zfau = makemesh_rotated_rectangular_source(
            x_east, y_north, centri_depth, strike, dip, length_short, delta, theta
        )

        # reject degenerate rectangle: the area must not be too small,
        # otherwise Green's function becomes NaN and crashes the SVD
        area_rect = length_long*length_short
        if area_rect < 1e-6:
            log_posterior_value = -9e15
            return log_posterior_value  # degenerate rectangle, reject

        # after modeling fault geometry, we can calculate the moment magnitude
        # if the moment magnitude is much deviated from the prior Mw,
        # we don't need to further calculate green functions
        momentmag = calc_moment_rect(trired, p, q, r, slip, velo_file_)

        if momentmag < Mw_prior - 1 or momentmag > Mw_prior + 1:
            log_posterior_value = -9e15
            return log_posterior_value  # this magnitude is not reasonable

        else:  # otherwise, we can calculate data likelihood values
            data = data_use

            if data[0] is not None:  # yes, we have insar data
                num_dataset = len(data[0])  # how many insar datasets we have
                for i in range(num_dataset):
                    data_path = home + '/' + str(data[0][i])

                    InSARdata  = get_InSAR_LOS_data(data_path)
                    # data point positions are given in lon/lat (degree),
                    # convert them to UTM (km)
                    InSARcoord = convert_to_utm_with_specified_zone(InSARdata[:, 0:3], zone_num, zone_letter)
                    InSARvec   = InSARdata[:, 3:6]
                    InSARlos   = InSARdata[:, 6]

                    numdata    = InSARdata.shape[0]

                    sigma      = 10**model[sigma_index]
                    sigma_index = sigma_index + 1  # once loops a dataset, increase the index

                    # if the data covariance matrix is available
                    if data_cov[0] is not None:
                        cov_path = home + '/' + str(data_cov[0][i])
                        insar_cov = np.load(cov_path)
                    else:
                        W = np.ones(numdata)
                        insar_cov = np.diag(W)

                    # calculate data likelihood using rectangular Green's functions
                    if green_flag == 1:
                        grn, datavec = grn_fun_InSAR_rect_cutde(InSARcoord, InSARvec, InSARlos, trired, p, q, r, rake, 0.25)
                    if green_flag == 2:
                        grn, datavec = grn_fun_InSAR_rect_store(InSARcoord, InSARvec, InSARlos, trired, p, q, r, rake, green_store, store_id, velo_file_)

                    # if NaN exists
                    index = np.where(np.isnan(grn))
                    grn[index] = 0

                    # rectangular Green's: 2 columns per patch
                    # (rake-parallel, rake-perpendicular); for the uniform
                    # slip we only need the rake-parallel column
                    grn_ = grn[:, 0].reshape((numdata, 1))

                    objfnllikeli, resdata = likelinew(slip, grn_, datavec, insar_cov)

                    # obtain log of posterior
                    log_value = -numdata/2*np.log10(sigma) - (1/(2*sigma))*objfnllikeli*(np.log10(math.exp(1)))
                    log_posterior_value = log_posterior_value + log_value

            if data[1] is not None:  # yes, we have gnss data
                num_dataset = len(data[1])
                for i in range(num_dataset):
                    data_path = home + '/' + str(data[1][i])

                    GNSScoord, GNSSdisp = get_static_GNSS_disp(data_path)
                    # data point positions are given in lon/lat (degree),
                    # convert them to UTM (km)
                    GNSScoord = convert_to_utm_with_specified_zone(GNSScoord, zone_num, zone_letter)
                    numdata    = GNSSdisp.size

                    sigma      = 10**model[sigma_index]
                    sigma_index = sigma_index + 1  # once loops a dataset, increase the index

                    # if the data covariance matrix is available
                    if data_cov[1] is not None:
                        cov_path = home + '/' + str(data_cov[1][i])
                        gnss_cov = np.load(cov_path)
                    else:
                        W = np.ones(numdata)
                        gnss_cov = np.diag(W)

                    # calculate data likelihood using rectangular Green's functions
                    if green_flag == 1:
                        grn, datavec = grn_fun_GNSS_rect_cutde(GNSScoord, GNSSdisp, trired, p, q, r, rake, nu)
                    if green_flag == 2:
                        grn, datavec = grn_fun_GNSS_rect_store(GNSScoord, GNSSdisp, trired, p, q, r, rake, green_store, store_id, velo_file_)

                    # if NaN exists
                    index = np.where(np.isnan(grn))
                    grn[index] = 0

                    # rectangular Green's: 2 columns per patch
                    # (rake-parallel, rake-perpendicular); for the uniform
                    # slip we only need the rake-parallel column
                    grn_ = grn[:, 0].reshape((numdata, 1))

                    objfnllikeli, resdata = likelinew(slip, grn_, datavec, gnss_cov)

                    # obtain log of posterior
                    log_value = -numdata/2*np.log10(sigma) - (1/(2*sigma))*objfnllikeli*(np.log10(math.exp(1)))
                    log_posterior_value = log_posterior_value + log_value

            if data[2] is not None:  # yes, we have levelling data
                num_dataset = len(data[2])
                for i in range(num_dataset):
                    data_path = home + '/' + str(data[2][i])

                    Levelcoord, Leveldisp = get_static_level(data_path)
                    # data point positions are given in lon/lat (degree),
                    # convert them to UTM (km)
                    Levelcoord = convert_to_utm_with_specified_zone(Levelcoord, zone_num, zone_letter)
                    numdata     = Leveldisp.size

                    sigma       = 10**model[sigma_index]
                    sigma_index = sigma_index + 1  # once loops a dataset, increase the index

                    # if the data covariance matrix is available
                    if data_cov[2] is not None:
                        cov_path = home + '/' + str(data_cov[2][i])
                        level_cov = np.load(cov_path)
                    else:
                        W = np.ones(numdata)
                        level_cov = np.diag(W)

                    # calculate data likelihood using rectangular Green's functions
                    if green_flag == 1:
                        grn, datavec = grn_fun_level_rect_cutde(Levelcoord, Leveldisp, trired, p, q, r, rake, nu)
                    if green_flag == 2:
                        grn, datavec = grn_fun_level_rect_store(Levelcoord, Leveldisp, trired, p, q, r, rake, green_store, store_id, velo_file_)

                    # if NaN exists
                    index = np.where(np.isnan(grn))
                    grn[index] = 0

                    # rectangular Green's: 2 columns per patch
                    # (rake-parallel, rake-perpendicular); for the uniform
                    # slip we only need the rake-parallel column
                    grn_ = grn[:, 0].reshape((numdata, 1))

                    objfnllikeli, resdata = likelinew(slip, grn_, datavec, level_cov)

                    # obtain log of posterior
                    log_value = -numdata/2*np.log10(sigma) - (1/(2*sigma))*objfnllikeli*(np.log10(math.exp(1)))
                    log_posterior_value = log_posterior_value + log_value

    pdf = np.float64(log_posterior_value)
    return pdf


def posterior_single_rotated_rectangular_source(model, home, data_use, data_cov, Mw_prior, green_flag, green_store, store_id, nu, velo_file):
    '''
    This designs a posterior function for source parameters of a single
    rotated rectangular source.

    UTM version: data point positions are given in UTM coordinates
    (easting/northing in km) and model[0]/model[1] are the easting/northing
    (km) of the rectangle center, following the data format and usage of
    run_simulatedEQ_a_rhombus_source_synthetic_case0708. No lon/lat -> UTM
    conversion is performed inside this function; it is identical to
    posterior_single_rotated_rectangular_source_i except that the utm
    conversions of the fault center and of the data point coordinates are
    removed.

    The fault plane is a rectangle whose long side forms an angle theta with
    the strike direction on the fault plane:
    - The long side has length length_long = length_short + delta with
      delta >= 0, so the long side is never shorter than the short side.
    - theta is measured counter-clockwise from the strike direction to the
      long-side direction as viewed from the hanging wall toward the
      footwall (0 deg = long side along strike, 90 deg = long side along
      up-dip), in [-90, 90].

    The likelihood part follows posterior_multi_rectangular_sources_i of
    posteriors.py for one source (rectangular Green's functions of
    foward_model.py, rake-parallel component only for the uniform slip),
    except that for all data types the actual rake is passed to the Green's
    function and the rake-parallel column is used (equivalent to computing
    at rake = 0 and combining the strike/dip columns with cos(rake)/sin(rake)),
    and sigma = 10**model[sigma_index] is used consistently for InSAR, GNSS
    and leveling data.

    IN:
        model: source parameters of a rotated rectangular source
               model[0]  = x_east        (km, UTM)
               model[1]  = y_north       (km, UTM)
               model[2]  = centri_depth  (km)
               model[3]  = strike        (degree)
               model[4]  = dip           (degree)
               model[5]  = length_short  (km), length of the short side
               model[6]  = delta         (km), non-negative increment,
                             length of the long side = length_short + delta
               model[7]  = theta         (degree), angle from the strike
                             direction to the long-side direction on the
                             fault plane, in [-90, 90]
               model[8]  = rake          (degree)
               model[9]  = slip          (m)
               model[10:] = sigma parameters for each dataset
        home: Home directory
        data_use: filenames of datasets
        data_cov: covariance matrix files of datasets (or None)
        Mw_prior: a moment magnitude prior
        green_flag: decide which way to calculate Green's function
        green_store: where the Green's function is stored
        store_id: id of the Green's function store
        nu: Poisson's ratio
        velo_file: the velocity structure file
    OUT:
        a value of the posterior function for source parameters given observations
    '''
    from math import radians
    import math
    import numpy as np

    from foward_model import grn_fun_InSAR_rect_cutde
    from foward_model import grn_fun_InSAR_rect_store
    from foward_model import grn_fun_GNSS_rect_cutde
    from foward_model import grn_fun_GNSS_rect_store
    from foward_model import grn_fun_level_rect_cutde
    from foward_model import grn_fun_level_rect_store

    # data/moment/likelihood helpers of the shared source code
    # (imported, NOT modified)
    from posteriors import get_InSAR_LOS_data
    from posteriors import get_static_GNSS_disp
    from posteriors import get_static_level
    from posteriors import calc_moment_rect
    from posteriors import likelinew

    # get source parameters of the rotated rectangular fault plane
    # x_east and y_north are already UTM coordinates in km, no conversion
    x_east       = model[0]
    y_north      = model[1]
    centri_depth = model[2]
    strike       = model[3]
    dip          = model[4]
    length_short = model[5]
    delta        = model[6]
    theta        = model[7]
    rake         = model[8]   # unit is degree
    slip         = model[9]
    slip         = slip.reshape(1, 1)  # 1D to 2D array

    if velo_file is None:
        velo_file_ = velo_file
    else:
        velo_file_ = home + '/' + velo_file

    # global parameters
    log_posterior_value = 0
    sigma_index = 10  # sigma parameters begin from index 10

    # first, we need check if the fault geometry is reasonable
    # the short side must be positive and delta must be non-negative, so
    # that the long side is never shorter than the short side
    if length_short <= 0 or delta < 0:
        log_posterior_value = -9e15
        return log_posterior_value  # this geometry is not reasonable

    # the topmost vertex must not be above the Earth's surface; its depth
    # deviation from the center K is at most
    # 0.5*sin(dip)*(long_side*|sin(theta)| + short_side*|cos(theta)|)
    length_long = length_short + delta
    dh = 0.5*np.sin(radians(dip))*(length_long*np.abs(np.sin(radians(theta)))
                                   + length_short*np.abs(np.cos(radians(theta))))
    if dh > centri_depth:
        log_posterior_value = -9e15
        return log_posterior_value  # this geometry is not reasonable

    else:  # otherwise, we can model the fault geometry
        p, q, r, trired, xfau, yfau, zfau = makemesh_rotated_rectangular_source(
            x_east, y_north, centri_depth, strike, dip, length_short, delta, theta
        )

        # reject degenerate rectangle: the area must not be too small,
        # otherwise Green's function becomes NaN and crashes the SVD
        area_rect = length_long*length_short
        if area_rect < 1e-6:
            log_posterior_value = -9e15
            return log_posterior_value  # degenerate rectangle, reject

        # after modeling fault geometry, we can calculate the moment magnitude
        # if the moment magnitude is much deviated from the prior Mw,
        # we don't need to further calculate green functions
        momentmag = calc_moment_rect(trired, p, q, r, slip, velo_file_)

        if momentmag < Mw_prior - 1 or momentmag > Mw_prior + 1:
            log_posterior_value = -9e15
            return log_posterior_value  # this magnitude is not reasonable

        else:  # otherwise, we can calculate data likelihood values
            data = data_use

            if data[0] is not None:  # yes, we have insar data
                num_dataset = len(data[0])  # how many insar datasets we have
                for i in range(num_dataset):
                    data_path = home + '/' + str(data[0][i])

                    InSARdata  = get_InSAR_LOS_data(data_path)
                    # data point positions are already UTM coordinates (km),
                    # use them directly without conversion
                    InSARcoord = InSARdata[:, 0:3]
                    InSARvec   = InSARdata[:, 3:6]
                    InSARlos   = InSARdata[:, 6]

                    numdata    = InSARdata.shape[0]

                    sigma      = 10**model[sigma_index]
                    sigma_index = sigma_index + 1  # once loops a dataset, increase the index

                    # if the data covariance matrix is available
                    if data_cov[0] is not None:
                        cov_path = home + '/' + str(data_cov[0][i])
                        insar_cov = np.load(cov_path)
                    else:
                        W = np.ones(numdata)
                        insar_cov = np.diag(W)

                    # calculate data likelihood using rectangular Green's functions
                    if green_flag == 1:
                        grn, datavec = grn_fun_InSAR_rect_cutde(InSARcoord, InSARvec, InSARlos, trired, p, q, r, rake, 0.25)
                    if green_flag == 2:
                        grn, datavec = grn_fun_InSAR_rect_store(InSARcoord, InSARvec, InSARlos, trired, p, q, r, rake, green_store, store_id, velo_file_)

                    # if NaN exists
                    index = np.where(np.isnan(grn))
                    grn[index] = 0

                    # rectangular Green's: 2 columns per patch
                    # (rake-parallel, rake-perpendicular); for the uniform
                    # slip we only need the rake-parallel column
                    grn_ = grn[:, 0].reshape((numdata, 1))

                    objfnllikeli, resdata = likelinew(slip, grn_, datavec, insar_cov)

                    # obtain log of posterior
                    log_value = -numdata/2*np.log10(sigma) - (1/(2*sigma))*objfnllikeli*(np.log10(math.exp(1)))
                    log_posterior_value = log_posterior_value + log_value

            if data[1] is not None:  # yes, we have gnss data
                num_dataset = len(data[1])
                for i in range(num_dataset):
                    data_path = home + '/' + str(data[1][i])

                    GNSScoord, GNSSdisp = get_static_GNSS_disp(data_path)
                    # data point positions are already UTM coordinates (km),
                    # use them directly without conversion
                    numdata    = GNSSdisp.size

                    sigma      = 10**model[sigma_index]
                    sigma_index = sigma_index + 1  # once loops a dataset, increase the index

                    # if the data covariance matrix is available
                    if data_cov[1] is not None:
                        cov_path = home + '/' + str(data_cov[1][i])
                        gnss_cov = np.load(cov_path)
                    else:
                        W = np.ones(numdata)
                        gnss_cov = np.diag(W)

                    # calculate data likelihood using rectangular Green's functions
                    if green_flag == 1:
                        grn, datavec = grn_fun_GNSS_rect_cutde(GNSScoord, GNSSdisp, trired, p, q, r, rake, nu)
                    if green_flag == 2:
                        grn, datavec = grn_fun_GNSS_rect_store(GNSScoord, GNSSdisp, trired, p, q, r, rake, green_store, store_id, velo_file_)

                    # if NaN exists
                    index = np.where(np.isnan(grn))
                    grn[index] = 0

                    # rectangular Green's: 2 columns per patch
                    # (rake-parallel, rake-perpendicular); for the uniform
                    # slip we only need the rake-parallel column
                    grn_ = grn[:, 0].reshape((numdata, 1))

                    objfnllikeli, resdata = likelinew(slip, grn_, datavec, gnss_cov)

                    # obtain log of posterior
                    log_value = -numdata/2*np.log10(sigma) - (1/(2*sigma))*objfnllikeli*(np.log10(math.exp(1)))
                    log_posterior_value = log_posterior_value + log_value

            if data[2] is not None:  # yes, we have levelling data
                num_dataset = len(data[2])
                for i in range(num_dataset):
                    data_path = home + '/' + str(data[2][i])

                    Levelcoord, Leveldisp = get_static_level(data_path)
                    # data point positions are already UTM coordinates (km),
                    # use them directly without conversion
                    numdata     = Leveldisp.size

                    sigma       = 10**model[sigma_index]
                    sigma_index = sigma_index + 1  # once loops a dataset, increase the index

                    # if the data covariance matrix is available
                    if data_cov[2] is not None:
                        cov_path = home + '/' + str(data_cov[2][i])
                        level_cov = np.load(cov_path)
                    else:
                        W = np.ones(numdata)
                        level_cov = np.diag(W)

                    # calculate data likelihood using rectangular Green's functions
                    if green_flag == 1:
                        grn, datavec = grn_fun_level_rect_cutde(Levelcoord, Leveldisp, trired, p, q, r, rake, nu)
                    if green_flag == 2:
                        grn, datavec = grn_fun_level_rect_store(Levelcoord, Leveldisp, trired, p, q, r, rake, green_store, store_id, velo_file_)

                    # if NaN exists
                    index = np.where(np.isnan(grn))
                    grn[index] = 0

                    # rectangular Green's: 2 columns per patch
                    # (rake-parallel, rake-perpendicular); for the uniform
                    # slip we only need the rake-parallel column
                    grn_ = grn[:, 0].reshape((numdata, 1))

                    objfnllikeli, resdata = likelinew(slip, grn_, datavec, level_cov)

                    # obtain log of posterior
                    log_value = -numdata/2*np.log10(sigma) - (1/(2*sigma))*objfnllikeli*(np.log10(math.exp(1)))
                    log_posterior_value = log_posterior_value + log_value

    pdf = np.float64(log_posterior_value)
    return pdf


########---------------------------------end of code------------------------------########

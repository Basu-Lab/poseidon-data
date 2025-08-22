#! /usr/bin/env python
# -*- coding: utf-8 -*-
#
#
# Copyright 2016-2025 Juliane Mai - juliane.mai(at)uwaterloo.ca
#
# License
# This file is part of Juliane Mai's personal code library.
#
# Juliane Mai's datastream code library is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# Juliane Mai's datastream code library is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Lesser General Public License for more details.

# You should have received a copy of the GNU Lesser General Public License
# along with Juliane Mai's datastream code library.  If not, see <http://www.gnu.org/licenses/>.

# This script is to repeat Nitin's trend analysis for soluble P concentration in Great Lakes
# with data we retrieved from DataStream.
#
# Publication:
#       Singh, N.K., Van Meter, K.J. & Basu, N.B.
#       Widespread increases in soluble phosphorus concentrations in streams across the
#       transboundary Great Lakes Basin.
#       Nat. Geosci. 16, 893–900 (2023).
#       https://doi.org/10.1038/s41561-023-01257-5
#
# python perform_nitins_trend_analysis.py -i '../../data/step_3_merged_data/20250729' -m 15 -y 2 -a 0.05

# python perform_nitins_trend_analysis.py -i '../../data/step_3_merged_data/20250813' -m 0 -y 12 -a 0.05



# number of lags considered for auto-correlation
# nlag=1               proposed for Yue-Wang
# nlag=3               proposed for Maed-Rao
# nlag=None            uses all available lags
# nlag='significant'   adjusts Yue-Wang for using only lags that are significantly different from 0 (which is what Hamed-Rao already does)
nlag = 'significant'   # 1  # None == 'all'  # 'significant' == use only significant lags (is already in place for Hamed-Rao with None)

import os
import sys

# -----------------------
# add subolder scripts/lib to search path
# -----------------------
dir_path = os.path.dirname(os.path.realpath(__file__))
sys.path.append(dir_path+'/lib')


import argparse
import json
import numpy as np
import time
from scipy.stats import norm
import pymannkendall as mk     # some modifications, i.e,
#                              #    (a) dump ACF values
#                              #    (b) use only significant lags for Yue-Wang
#                              #    (c) fix de-trending bug in Hamed-Rao
#                              #    (d) use ACF calulation that allows for missing values in Hamed-Rao
#                              # code: /Users/julemai/.pyenv/versions/3.11.9/envs/env-3.11.9/lib/python3.11/site-packages/pymannkendall/pymannkendall.py

import color                            # in lib/
from brewer        import get_brewer    # in lib/
from str2tex       import str2tex       # in lib/


import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

plt.close('all')


outtype            = 'png'
nutrient_types     = 'nitrogen,total phosphorus,dissolved phosphorus'
inputpath          = os.path.join('..','..','data','step_3_merged_data','20250813') #'20250810') #'20250729')
outputpath         = os.path.join('..','..','data','step_x_post-processing','nitins_trend_analysis')
min_years_with_obs = 15
max_years_no_data  = 2
alpha              = 0.05  #0.99999

parser  = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter,
                                  description='''Do Nitin's trend analysis.''')
parser.add_argument('-n', '--nutrient_types', action='store', default=nutrient_types, dest='nutrient_types',
                    help="Name of nutrient to be processes. Can be one of following or a comma-separated list of them: ['nitrogen', 'total phosphorus', 'dissolved phosphorus'].")
parser.add_argument('-i', '--inputpath', action='store', default=inputpath, dest='inputpath',
                    help="Path with all the input files (Default: ./")
parser.add_argument('-m', '--min_years_with_obs', action='store', default=min_years_with_obs, dest='min_years_with_obs',
                    help="Minimum nunber of years with data; important for reading pre-processed data. (Default: 15)")
parser.add_argument('-y', '--max_years_no_data', action='store', default=max_years_no_data, dest='max_years_no_data',
                    help="Maximum number of years with missing data; important for processing. (Default: 2)")
parser.add_argument('-a', '--alpha', action='store', default=alpha, dest='alpha',
                    help="Significance level. (Default: 0.05)")

args               = parser.parse_args()
inputpath          = args.inputpath
nutrient_types     = args.nutrient_types
min_years_with_obs = args.min_years_with_obs
max_years_no_data  = args.max_years_no_data
alpha              = args.alpha

nutrient_types = nutrient_types.split(',')
min_years_with_obs = int(min_years_with_obs)
max_years_no_data  = int(max_years_no_data)
alpha              = float(alpha)

del parser, args


if not(os.path.exists(outputpath)):
    os.mkdir(outputpath)

bbox_lake_winnipeg = {'min_lat':45.5,'max_lat':55.6,'min_lon':-118.0,'max_lon':-89.3}


# # filtered data (not merged yet)
# filenames = ['Inorganic_nitrogen_(ammonia_nitrate_and_nitrite)_obs.json', 
#              'Inorganic_nitrogen_(nitrate_and_nitrite)_obs.json', 
#              'Nitrate_obs.json', 
#              'Nitrite_obs.json', 
#              'Organic_Nitrogen_obs.json', 
#              'Orthophosphate_obs.json', 
#              'Soluble_Reactive_Phosphorus_(SRP)_obs.json', 
#              'Total_Nitrogen_mixed_forms_obs.json', 
#              'Total_Phosphorus_mixed_forms_obs.json']

# for filename in filenames:
#     with open(os.path.join(os.path.join('..','..','data','step_2_filtered_data','20250810'),filename), 'r', encoding='utf-8') as ff:   # '20250728'
#         tmp = json.load(ff)

#     n_station_in_lake_winnipeg = np.sum( [ float(tmp['value'][kk]['Latitude']) < bbox_lake_winnipeg['max_lat'] and
#                                            float(tmp['value'][kk]['Latitude']) > bbox_lake_winnipeg['min_lat'] and
#                                            float(tmp['value'][kk]['Longitude']) < bbox_lake_winnipeg['max_lon'] and
#                                            float(tmp['value'][kk]['Longitude']) > bbox_lake_winnipeg['min_lon']
#                                            for kk in range(len(tmp['value'])) ])
#     n_obs_in_lake_winnipeg = np.sum( [ len(tmp['value'][kk]['observations']) for kk in range(len(tmp['value']))
#                                             if float(tmp['value'][kk]['Latitude']) < bbox_lake_winnipeg['max_lat'] and
#                                                float(tmp['value'][kk]['Latitude']) > bbox_lake_winnipeg['min_lat'] and
#                                                float(tmp['value'][kk]['Longitude']) < bbox_lake_winnipeg['max_lon'] and
#                                                float(tmp['value'][kk]['Longitude']) > bbox_lake_winnipeg['min_lon']
#                                          ] )

#     print("Number of stations in Lake Winnipeg area ({:58s}): {} ({} obs)".format(filename,n_station_in_lake_winnipeg,n_obs_in_lake_winnipeg))

# stop

if True:

    stations = {}
    station_5yr_mean = {}
    station_annual_mean = {}
    trend_original = {}
    trend_hamed_rao = {}
    #trend_hamed_rao_detrend = {} # is same as original Hamed-Rao
    trend_hamed_rao_nanacf = {}
    trend_yue_wang = {}
    trends = {}
    json_all_stations = {}

    for nutrient_type in nutrient_types:
        print('---------------')
        print(nutrient_type)
        print('---------------')
        filename = os.path.join(inputpath,'daily_concentration_{}_min-years-{}.json'.format(nutrient_type.replace(' ','-'),min_years_with_obs))
        with open(filename, 'r', encoding='utf-8') as ff:
            json_all_stations[nutrient_type] = json.load(ff)

        stations[nutrient_type] = list(json_all_stations[nutrient_type].keys())

        n_station_in_lake_winnipeg = np.sum( [ float(json_all_stations[nutrient_type][kk]['lat']) < bbox_lake_winnipeg['max_lat'] and
                                       float(json_all_stations[nutrient_type][kk]['lat']) > bbox_lake_winnipeg['min_lat'] and
                                       float(json_all_stations[nutrient_type][kk]['lon']) < bbox_lake_winnipeg['max_lon'] and
                                       float(json_all_stations[nutrient_type][kk]['lon']) > bbox_lake_winnipeg['min_lon']
                                       for kk in stations[nutrient_type] ])
        n_obs_in_lake_winnipeg = np.sum( [ len(json_all_stations[nutrient_type][kk]['data_obs']) for kk in stations[nutrient_type]
                                            if float(json_all_stations[nutrient_type][kk]['lat']) < bbox_lake_winnipeg['max_lat'] and
                                               float(json_all_stations[nutrient_type][kk]['lat']) > bbox_lake_winnipeg['min_lat'] and
                                               float(json_all_stations[nutrient_type][kk]['lon']) < bbox_lake_winnipeg['max_lon'] and
                                               float(json_all_stations[nutrient_type][kk]['lon']) > bbox_lake_winnipeg['min_lon']
                                         ] )
        print("Number of stations in Lake Winnipeg area (pre-filter): {} ({} obs)".format(n_station_in_lake_winnipeg,n_obs_in_lake_winnipeg))

        n_2014_2018 = np.sum([ np.sum([ str(jj) in np.unique([ ii[0:4] for ii in json_all_stations[nutrient_type][kk]['data_obs'] ]) for jj in range(2014,2019) ]) == 5 for kk in stations[nutrient_type] ])
        n_2013_2017 = np.sum([ np.sum([ str(jj) in np.unique([ ii[0:4] for ii in json_all_stations[nutrient_type][kk]['data_obs'] ]) for jj in range(2013,2018) ]) == 5 for kk in stations[nutrient_type] ])
        n_2012_2016 = np.sum([ np.sum([ str(jj) in np.unique([ ii[0:4] for ii in json_all_stations[nutrient_type][kk]['data_obs'] ]) for jj in range(2012,2017) ]) == 5 for kk in stations[nutrient_type] ])

        print("Number of stations with data each year 2012-2016: {} of {}".format(n_2012_2016, len(stations[nutrient_type])))
        print("Number of stations with data each year 2013-2017: {} of {}".format(n_2013_2017, len(stations[nutrient_type])))
        print("Number of stations with data each year 2014-2018: {} of {}".format(n_2014_2018, len(stations[nutrient_type])))

        # Number of stations with data each year 2012-2016: 335 of 358
        # Number of stations with data each year 2013-2017: 337 of 358
        # Number of stations with data each year 2014-2018: 338 of 358

        # use 2014-2019
        stations[nutrient_type] = [ istation for istation in stations[nutrient_type] if (np.sum([ str(jj) in np.unique([ ii[0:4] for ii in json_all_stations[nutrient_type][istation]['data_obs'] ]) for jj in range(2014,2019) ]) == 5) ]

        # ---------------------
        # five year mean concentration: 2014-2018
        # ---------------------
        # collect all observations per year --> flatten --> derive mean
        station_5yr_mean[nutrient_type] =  { istation: np.mean([ x for xs in
                                                  [ [ json_all_stations[nutrient_type][istation]['data_obs'][iobs] for iobs in json_all_stations[nutrient_type][istation]['data_obs']
                                                          if iobs[0:4] == str(iyear) ]
                                                        for iyear in range(2014,2019) ]
                                                  for x in xs ])
                                  for istation in stations[nutrient_type] }

        # ---------------------
        # annual mean concentrations for each watershed for each year (2002-2018)
        # ---------------------
        # start with all stations again
        stations[nutrient_type] = list(json_all_stations[nutrient_type].keys())

        # derive annual means (2002-2018) --> now: (2002-2025)
        station_annual_mean[nutrient_type] = { istation: { iyear:
                                                #np.mean([ json_all_stations[nutrient_type][istation]['data_obs'][iobs] for iobs in json_all_stations[nutrient_type][istation]['data_obs'] if iobs[0:4] == str(iyear) ])
                                                np.median([ json_all_stations[nutrient_type][istation]['data_obs'][iobs] for iobs in json_all_stations[nutrient_type][istation]['data_obs'] if iobs[0:4] == str(iyear) ])
                                                if  len([ json_all_stations[nutrient_type][istation]['data_obs'][iobs] for iobs in json_all_stations[nutrient_type][istation]['data_obs'] if iobs[0:4] == str(iyear) ])>0
                                                else np.nan
                                            #for iyear in range(2002,2019) }
                                            for iyear in range(2002,2026) }
                                    for istation in stations[nutrient_type] }

        # filter out stations that have nan's in them: at most <max_years_no_data> years with missing data
        stations[nutrient_type] = [ istation for istation in stations[nutrient_type] if (np.sum([ np.isnan(station_annual_mean[nutrient_type][istation][ii]) for ii in station_annual_mean[nutrient_type][istation] ])<=max_years_no_data)]
        print('Number of stations with at most {} NaN in annual means: {}'.format(max_years_no_data,len(stations[nutrient_type])))

        n_station_in_lake_winnipeg = np.sum( [ float(json_all_stations[nutrient_type][kk]['lat']) < bbox_lake_winnipeg['max_lat'] and
                                       float(json_all_stations[nutrient_type][kk]['lat']) > bbox_lake_winnipeg['min_lat'] and
                                       float(json_all_stations[nutrient_type][kk]['lon']) < bbox_lake_winnipeg['max_lon'] and
                                       float(json_all_stations[nutrient_type][kk]['lon']) > bbox_lake_winnipeg['min_lon']
                                       for kk in stations[nutrient_type] ])
        n_obs_in_lake_winnipeg = np.sum( [ len(json_all_stations[nutrient_type][kk]['data_obs']) for kk in stations[nutrient_type]
                                            if float(json_all_stations[nutrient_type][kk]['lat']) < bbox_lake_winnipeg['max_lat'] and
                                               float(json_all_stations[nutrient_type][kk]['lat']) > bbox_lake_winnipeg['min_lat'] and
                                               float(json_all_stations[nutrient_type][kk]['lon']) < bbox_lake_winnipeg['max_lon'] and
                                               float(json_all_stations[nutrient_type][kk]['lon']) > bbox_lake_winnipeg['min_lon']
                                         ] )
        print("Number of stations in Lake Winnipeg area (post-filter): {} ({} obs)".format(n_station_in_lake_winnipeg,n_obs_in_lake_winnipeg))

        # ---------------------
        # Mann-Kendall Trend Test
        # description: https://pypi.org/project/pymannkendall/
        # ---------------------
        trend_original[nutrient_type]  = { istation: { 'trend': mk.original_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha).trend,
                                                       'slope': mk.original_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha).slope,
                                                       'intercept': mk.original_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha).intercept }
                                           for istation in stations[nutrient_type] }
        trend_hamed_rao[nutrient_type] = { istation: { 'trend': mk.hamed_rao_modification_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).trend,
                                                       'slope': mk.hamed_rao_modification_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).slope,
                                                       'intercept': mk.hamed_rao_modification_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).intercept,
                                                       'acf_1': mk.hamed_rao_modification_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).acf_1 }
                                           for istation in stations[nutrient_type] }
        # trend_hamed_rao_detrend[nutrient_type] = { istation: { 'trend': mk.hamed_rao_modification_detrend_fix_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).trend,
        #                                                        'slope': mk.hamed_rao_modification_detrend_fix_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).slope,
        #                                                        'intercept': mk.hamed_rao_modification_detrend_fix_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).intercept,
        #                                                        'acf_1': mk.hamed_rao_modification_detrend_fix_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).acf_1 }
        #                                    for istation in stations[nutrient_type] }
        trend_hamed_rao_nanacf[nutrient_type] = { istation: { 'trend': mk.hamed_rao_modification_nanacf_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).trend,
                                                              'slope': mk.hamed_rao_modification_nanacf_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).slope,
                                                              'intercept': mk.hamed_rao_modification_nanacf_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).intercept,
                                                              'acf_1': mk.hamed_rao_modification_nanacf_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).acf_1 }
                                           for istation in stations[nutrient_type] }
        trend_yue_wang[nutrient_type]  = { istation: { 'trend': mk.yue_wang_modification_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).trend,
                                                       'slope': mk.yue_wang_modification_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).slope,
                                                       'intercept': mk.yue_wang_modification_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).intercept,
                                                       'acf_1': mk.yue_wang_modification_test([ [station_annual_mean[nutrient_type][istation][ii]] for ii in station_annual_mean[nutrient_type][istation] ],alpha=alpha,lag=nlag).acf_1 }
                                           for istation in stations[nutrient_type] }
        trends[nutrient_type] = [ trend_original[nutrient_type],
                                  trend_hamed_rao[nutrient_type],
                                  #trend_hamed_rao_detrend[nutrient_type],
                                  trend_hamed_rao_nanacf[nutrient_type],
                                  trend_yue_wang[nutrient_type] ]
            

    # ----------------------
    # plot map
    # ----------------------
    trends_str = ['trend_original', 'trend_hamed_rao', 'trend_hamed_rao_nanacf', 'trend_yue_wang'] #'trend_hamed_rao_detrend', 
    regions = ['canada', 'erie-ontario-huron']

    if True: #False: #True:
    
        for region in regions:

            #iouttype = 'png'
            iouttype = outtype
                    
            # -------------------------------------------------------------------------
            # General settings
            #
            dobw      = False # True: black & white
            docomp    = True  # True: Print classification on top of modules
            dosig     = False  # True: add signature to plot
            dolegend  = False # True: add legend to each subplot
            doabc     = False # True: add subpanel numbering
            dotitle   = True  # True: add catchment titles to subpanels

            # -------------------------------------------------------------------------
            # Customize plots
            #
            usetex = False

            # Main plot
            nrow        = 2           # # of rows of subplots per figure
            ncol        = 1           # # of columns of subplots per figure
            hspace      = 0.04         # x-space between subplots
            vspace      = 0.06        # y-space between subplots
            right       = 0.9         # right space on page
            textsize    = 8           # standard text size
            dxabc       = 0.3         # % of (max-min) shift to the right from left y-axis for a,b,c,... labels
            # dyabc       = -13       # % of (max-min) shift up from lower x-axis for a,b,c,... labels
            dyabc       = 2.0         # % of (max-min) shift up from lower x-axis for a,b,c,... labels
            dxsig       = 0.01        # % of (max-min) shift to the right from left y-axis for signature
            dysig       = 0.01       # % of (max-min) shift up from lower x-axis for signature
            dxtit       = 0           # % of (max-min) shift to the right from left y-axis for title
            dytit       = 1.3         # % of (max-min) shift up from lower x-axis for title

            lwidth      = 0.5         # linewidth
            elwidth     = 1.0         # errorbar line width
            alwidth     = 0.5         # axis line width
            glwidth     = 0.5         # grid line width
            msize       = 3.0         # marker size
            mwidth      = 1.0         # marker edge width
            mcol1       = '0.0'       # primary marker colour
            mcol2       = '0.4'                     # secondary
            mcol3       = '0.0' # third
            mcols       = [color.colours('blue'), color.colours('red'), color.colours('gray'), '0.7', '0.7', '1.0']
            lcol1       = color.colours('blue')   # primary line colour
            lcol2       = '0.0'
            lcol3       = '0.0'
            lcols       = ['None', 'None', 'None', 'None', 'None', '0.0']
            hatches     = [None, None, None, None, None, '//']

            # Legend
            if region == 'canada':
                llxbbox     = 0.3           # x-anchor legend bounding box
                llybbox     = 0.0         # y-anchor legend bounding box
            elif region == 'erie-ontario-huron':
                llxbbox     = 0.7           # x-anchor legend bounding box
                llybbox     = 0.0         # y-anchor legend bounding box
            else:
                raise ValueError('Region {} not known.'.format(region))
            llrspace    = 0.          # spacing between rows in legend
            llcspace    = 1.0         # spacing between columns in legend
            llhtextpad  = 0.4         # the pad between the legend handle and text
            llhlength   = 1.5         # the length of the legend handles
            frameon     = False       # if True, draw a frame around the legend. If None, use rc

            # PNG
            dpi         = 600         # 150 for testing
            transparent = True
            bbox_inches = 'tight'
            pad_inches  = 0.035

            # Clock options
            ymax = 0.6
            ntextsize   = 'medium'       # normal textsize
            # modules
            bmod        = 0.5            # fraction of ymax from center to start module colours
            alphamod    = 0.7            # alpha channel for modules
            fwm         = 0.05           # module width to remove at sides
            ylabel1     = 1.15           # position of module names
            ylabel2     = 1.35           # position of class names
            mtextsize   = 'large'        # 1.3*textsize # textsize of module labels
            # bars
            bpar        = 0.4            # fraction of ymax from center to start with parameter bars
            fwb         = [0.7,0.4,0.3]  # width of bars
            plwidth     = 0.5
            # parameters in centre
            bplabel     = 0.1            # fractional distance of ymax of param numbers in centre from 0-line
            ptextsize   = 'medium'       # 'small' # 0.8*textsize # textsize of param numbers in centre
            # yaxis
            space4yaxis = 2              # space for y-axis (integer)
            ytextsize   = 'medium'       # 'small' # 0.8*textsize # textsize of y-axis
            sig         = 'J Mai' # sign the plot

            import matplotlib as mpl
            from matplotlib.patches import Rectangle, Circle, Polygon
            from mpl_toolkits.basemap import Basemap
            import matplotlib.pyplot as plt

            plt.close('all')
            mpl.use('TkAgg')

            fgcolor = 'black'
            bgcolor = 'white'


            # colors
            if dobw:
                c = np.linspace(0.2, 0.85, nmod)
                c = np.ones(nmod)*0.7
                c = [ str(i) for i in c ]
                ocean_color = '0.1'
            else:
                # c = [(165./255.,  0./255., 38./255.), # interception
                #      (215./255., 48./255., 39./255.), # snow
                #      (244./255.,109./255., 67./255.), # soil moisture
                #      (244./255.,109./255., 67./255.), # soil moisture
                #      (253./255.,174./255., 97./255.), # direct runoff
                #      (254./255.,224./255.,144./255.), # Evapotranspiration
                #      (171./255.,217./255.,233./255.), # interflow
                #      (116./255.,173./255.,209./255.), # percolation
                #      ( 69./255.,117./255.,180./255.), # routing
                #      ( 49./255., 54./255.,149./255.)] # geology
                c = get_brewer('rdylbu11', rgb=True)
                tmp = c.pop(5)   # rm yellow

                # use a colormap from Brewer module
                c         = color.get_brewer('gsdtol', rgb=True)[2:]
                cmap_gray = mpl.colors.ListedColormap(c)

                #c.insert(2,c[2]) # same colour for both soil moistures
                ocean_color = (151/256., 183/256., 224/256.)

                cc = color.get_brewer('dark_rainbow_256', rgb=True)
                cc = cc[::-1] # reverse colors
                cmap = mpl.colors.ListedColormap(cc)

                # green-pink colors
                cc = color.get_brewer('piyg10', rgb=True)
                cmap = mpl.colors.ListedColormap(cc)

                # reds
                cc = color.get_brewer('reds9', rgb=True)[2:]
                cmap = mpl.colors.ListedColormap(cc)


                
            if (outtype == 'pdf'):
                mpl.use('PDF') # set directly after import matplotlib
                from matplotlib.backends.backend_pdf import PdfPages
                # Customize: http://matplotlib.sourceforge.net/users/customizing.html
                mpl.rc('ps', papersize='a4', usedistiller='xpdf') # ps2pdf
                mpl.rc('figure', figsize=(10.97,11.69)) # adjusted # figsize=(10.97,11.69)) # a4 portrait
                if usetex:
                    mpl.rc('text', usetex=True)
                    if not serif:
                        #   r'\usepackage{helvet}',                             # use Helvetica
                        mpl.rcParams['text.latex.preamble'] = ( r'\usepackage[math,lf,mathtabular,footnotefigures]{MyriadPro}' + # use MyriadPro font
                                                                r'\renewcommand{\familydefault}{\sfdefault}' +                   # normal text font is sans serif
                                                                r'\figureversion{lining,tabular}' +
                                                                r'\usepackage{wasysym}' )                                        # for permil symbol (load after MyriadPro)
                    else:
                        mpl.rcParams['text.latex.preamble'] = r'\usepackage{wasysym}'                     # for permil symbol
                else:
                    # mpl.rc('font',**{'family':'sans-serif','sans-serif':['Helvetica']})
                    # mpl.rc('font',**{'family':'serif','serif':['times']})
                    mpl.rcParams['font.family'] = 'DejaVu Sans'
                mpl.rc('text.latex') #, unicode=True)
            elif (outtype == 'png'):
                mpl.use('Agg') # set directly after import matplotlib
                mpl.rc('figure', figsize=(10.97,11.69)) # a4 portrait
                if usetex:
                    mpl.rc('text', usetex=True)
                else:
                    #mpl.rc('font',**{'family':'sans-serif','sans-serif':['Helvetica']})
                    mpl.rc('font',**{'family':'serif','serif':['times']})
                mpl.rc('text.latex') #, unicode=True)
                mpl.rc('savefig', dpi=dpi, format='png')

            mpl.rc('text.latex') #, unicode=True)
            mpl.rc('font', size=textsize)
            mpl.rc('path', simplify=False) # do not remove
            # print(mpl.rcParams)
            mpl.rc('axes', linewidth=alwidth, edgecolor=fgcolor, facecolor=bgcolor, labelcolor=fgcolor)
            mpl.rc('figure', edgecolor=bgcolor, facecolor='grey')
            mpl.rc('grid', color=fgcolor)
            mpl.rc('lines', linewidth=lwidth, color=fgcolor)
            mpl.rc('patch', edgecolor=fgcolor)
            mpl.rc('savefig', edgecolor=bgcolor, facecolor=bgcolor)
            mpl.rc('patch', edgecolor=fgcolor)
            mpl.rc('text', color=fgcolor)
            mpl.rc('xtick', color=fgcolor)
            mpl.rc('ytick', color=fgcolor)

            t1 = time.time()

            ifig = 0

            if not(os.path.exists(os.path.join(outputpath,'maps'))):
                os.mkdir(os.path.join(outputpath,'maps'))

            if (iouttype == 'pdf'):
                # print('Plot PDF ', pdffile)
                pdffile     = os.path.join(outputpath,'maps','map_trend_concentrations_{}_lag={}_maxnodata={}_alpha={}.{}'.format(region,str(nlag),str(max_years_no_data),str(alpha),iouttype))
                pdf_pages = PdfPages(pdffile)
            elif (iouttype == 'png'):
                pngfile     = os.path.join(outputpath,'maps','map_trend_concentrations_{}_lag={}_maxnodata={}_alpha={}.{}'.format(region,str(nlag),str(max_years_no_data),str(alpha),iouttype))
                print('Plot PNG ', pngfile)
            else:
                print('Plot X')
            # figsize = mpl.rcParams['figure.figsize']

            ifig += 1
            iplot = 0
            # print('Plot - Fig ', ifig)
            fig = plt.figure(ifig)

            
            for inutrient_type,nutrient_type in enumerate(nutrient_types):
                for itrend,trend in enumerate(trends[nutrient_type]):


                    # -----------------------------------------
                    # Map of trend of concentrations
                    # -----------------------------------------
                    iplot += 1


                    # [left, bottom, width, height]
                    pos = [0.0+0.31*itrend,0.8-(inutrient_type*0.20),0.3,0.25]
                    sub = fig.add_axes(pos,frameon=False)

                    if ( region == 'north-america' ):
                        # Map: North America
                        llcrnrlon =  -125.   # lon: -131.36749999999995 to -60.98499999999996
                        urcrnrlon =   0.
                        llcrnrlat =   32.    # lat: 26.920416654000064 to 59.33374999800003
                        urcrnrlat =   62.
                        lat_1     =   49.0  # first  "equator"
                        lat_2     =   77.0  # second "equator"
                        lat_0     =   60.0 #(llcrnrlat+urcrnrlat)/2  # center of the map
                        lon_0     =  -91.5  # center of the map
                        parallels = np.arange( -80., 81., 10.),
                        meridians = np.arange(-180.,181., 20.)
                    elif ( region == 'canada' ):
                        # Map: Canada
                        llcrnrlon =  -126.
                        urcrnrlon =   -30.   # maybe -30 (more space lower right)
                        llcrnrlat =   34.
                        urcrnrlat =   62.
                        lat_1     =   45.   #(llcrnrlat+urcrnrlat)/2.  # first  "equator"
                        lat_2     =   55.   #(llcrnrlat+urcrnrlat)/2.  # second "equator"
                        lat_0     =   50.   #(llcrnrlat+urcrnrlat)/2.  # center of the map
                        lon_0     =   -90.  #(llcrnrlon+urcrnrlon)/2.  # center of the map
                    elif ( region == 'erie-ontario-huron' ):
                        # Map: Lake Erie-Ontario-Huron
                        llcrnrlon =  -85.0  # -93.0
                        urcrnrlon =  -73.0
                        llcrnrlat =   41.2  # 39.0
                        urcrnrlat =   47.0  # 51.0
                        lat_1     =  (llcrnrlat+urcrnrlat)/2.  # first  "equator"
                        lat_2     =  (llcrnrlat+urcrnrlat)/2.  # second "equator"
                        lat_0     =  (llcrnrlat+urcrnrlat)/2.  # center of the map
                        lon_0     =  (llcrnrlon+urcrnrlon)/2.  # center of the map
                    else:
                        raise ValueError('Region {} not defined.'.format(region))
                    
                    m = Basemap(projection='lcc',
                                llcrnrlon=llcrnrlon, urcrnrlon=urcrnrlon, llcrnrlat=llcrnrlat, urcrnrlat=urcrnrlat,
                                lat_1=lat_1, lat_2=lat_2, lat_0=lat_0, lon_0=lon_0,
                                resolution='i',
                                area_thresh=5000) # Lambert conformal

                    sub.spines['left'].set_visible(False)
                    sub.spines['right'].set_visible(False)
                    sub.spines['top'].set_visible(False)
                    sub.spines['bottom'].set_visible(False)

                    # # draw parallels and meridians.
                    # # labels: [left, right, top, bottom]
                    # m.drawparallels(parallels[0],  labels=[1,0,0,0], dashes=[1,1], linewidth=0.25, color='0.5')
                    # m.drawmeridians(meridians,labels=[0,0,0,1], dashes=[1,1], linewidth=0.25, color='0.5')

                    # draw cooastlines and countries
                    m.drawcoastlines(linewidth=0.1)
                    # m.drawmapboundary(fill_color='0.9', linewidth=0.0)
                    # m.drawcountries(color='black', linewidth=0.3)
                    # m.fillcontinents(color=None, lake_color=ocean_color)
                    m.fillcontinents(color='white',lake_color='0.9')
                    m.drawmapboundary(color=None)
                    # m.drawrivers(color='darkblue',linewidth=1.0,zorder=1000)


                    counter_notrend    = 0
                    counter_increasing = 0
                    counter_decreasing = 0
                    xx_notrend    = []
                    xx_increasing = []
                    xx_decreasing = []
                    yy_notrend    = []
                    yy_increasing = []
                    yy_decreasing = []
                    for iistation,istation in enumerate(stations[nutrient_type]):
                        
                        ilat = json_all_stations[nutrient_type][istation]['lat']
                        ilon = json_all_stations[nutrient_type][istation]['lon']
                        iitrend = trends[nutrient_type][itrend][istation]['trend']

                         # get right location
                        ix,iy = m(ilon, ilat)

                        if iitrend == 'no trend':
                            counter_notrend += 1
                            xx_notrend.append(ix)
                            yy_notrend.append(iy)
                        elif iitrend == 'increasing':
                            counter_increasing += 1
                            xx_increasing.append(ix)
                            yy_increasing.append(iy)
                        elif iitrend == 'decreasing':
                            counter_decreasing += 1
                            xx_decreasing.append(ix)
                            yy_decreasing.append(iy)                    
                        else:
                            raise ValueError('Trend {} not known!'.format(iitrend))

                    # plot notrend stations
                    icolor = '0.3'
                    imarker = '_'
                    sub.plot(xx_notrend, yy_notrend, marker=imarker, markersize=2.0,
                                 color=icolor, markerfacecolor=icolor, markeredgecolor=icolor,
                                 markeredgewidth=0.5, alpha=0.7, linewidth=0.0, zorder = 400,
                                 label=str2tex('no trend (n={}={:.0f}%)'.format(len(xx_notrend),len(xx_notrend)/len(stations[nutrient_type])*100.),usetex=usetex))
                    # plot increasing stations
                    icolor = color.colours('red')
                    imarker = '^'
                    sub.plot(xx_increasing, yy_increasing, marker=imarker, markersize=2.0,
                                 color=icolor, markerfacecolor=icolor, markeredgecolor=icolor,
                                 markeredgewidth=0.5, alpha=0.7, linewidth=0.0, zorder = 400,
                                 label=str2tex('increasing trend (n={}={:.0f}%)'.format(len(xx_increasing),len(xx_increasing)/len(stations[nutrient_type])*100.),usetex=usetex))
                    # plot decreasing stations
                    icolor = color.colours('blue')
                    imarker = 'v'
                    sub.plot(xx_decreasing, yy_decreasing, marker=imarker, markersize=2.0,
                                 color=icolor, markerfacecolor=icolor, markeredgecolor=icolor,
                                 markeredgewidth=0.5, alpha=0.7, linewidth=0.0, zorder = 400,
                                 label=str2tex('decreasing trend (n={}={:.0f}%)'.format(len(xx_decreasing),len(xx_decreasing)/len(stations[nutrient_type])*100.),usetex=usetex))

                    if ( region == 'canada' ):
                        xpos = 1.0
                    elif ( region == 'erie-ontario-huron' ):
                        xpos = 0.85
                    else:
                        raise ValueError('Region {} not defined.'.format(region))

                    # title = trend approach
                    if iplot <= len(trends_str):
                        #sub.text(0.5,0.98,str2tex("{}".format(nutrient_type).title(),usetex=usetex)),
                        title_string = 'Mann-Kendall '+trends_str[itrend].replace('trend_','trend (').replace('_','-').title()+')'
                        sub.text(0.5,1.01,str2tex(title_string,usetex=usetex),
                                         verticalalignment='bottom',horizontalalignment='center',
                                         fontsize=textsize+2,transform=sub.transAxes)

                    # title = nutrient type approach
                    if iplot%len(trends_str) == 1:
                        #sub.text(0.5,0.98,str2tex("{}".format(nutrient_type).title(),usetex=usetex)),
                        title_string = "{}".format(nutrient_type).title()
                        sub.text(-0.055,0.5,str2tex(title_string,usetex=usetex),
                                         verticalalignment='center',horizontalalignment='right',
                                         rotation=90,
                                         fontsize=textsize+2,transform=sub.transAxes)
                        title_string = "(N$_\mathrm{{stations}}$ = {})".format(len(stations[nutrient_type]))
                        sub.text(-0.01,0.5,str2tex(title_string,usetex=usetex),
                                         verticalalignment='center',horizontalalignment='right',
                                         rotation=90,
                                         fontsize=textsize,transform=sub.transAxes)

                    # legend
                    ll = plt.legend(frameon=frameon, ncol=1, bbox_to_anchor=(llxbbox,llybbox), loc='lower center',
                                   scatterpoints=1, numpoints=1,
                                   labelspacing=llrspace, columnspacing=llcspace, handletextpad=llhtextpad, handlelength=llhlength)
                    plt.setp(ll.get_texts(), fontsize='small')


            if (iouttype == 'pdf'):
                pdf_pages.savefig(fig)
                plt.close(fig)
            elif (iouttype == 'png'):
                fig.savefig(pngfile, transparent=transparent, bbox_inches=bbox_inches, pad_inches=pad_inches, dpi=dpi)
                plt.close(fig)


            # -------------------------------------------------------------------------
            # Finished
            #

            if (iouttype == 'pdf'):
                pdf_pages.close()
            elif (iouttype == 'png'):
                pass
            else:
                plt.show()

            t2    = time.time()
            # strin = '[m]: '+astr((t2-t1)/60.,1) if (t2-t1)>60. else '[s]: '+astr(t2-t1,0)
            # print('Time ', strin)

            if (iouttype == 'pdf'):
                print('Wrote: {}'.format(pdffile))
            elif (iouttype == 'png'):
                print('Wrote: {}'.format(pngfile))


    stop

                

    #----------------------
    # plot trends per station
    # ----------------------
    if True: 
        trends_str = ['trend_original', 'trend_hamed_rao', 'trend_hamed_rao_nanacf', 'trend_yue_wang']  # , 'trend_hamed_rao_detrend'

        stations_all = np.unique([x for xs in [ stations[nutrient_type] for nutrient_type in nutrient_types ] for x in xs ])
        for istation,station in enumerate(stations_all): #[0:100]:

            iouttype = outtype
                    
            # -------------------------------------------------------------------------
            # General settings
            #
            dobw      = False # True: black & white
            docomp    = True  # True: Print classification on top of modules
            dosig     = False  # True: add signature to plot
            dolegend  = False # True: add legend to each subplot
            doabc     = False # True: add subpanel numbering
            dotitle   = True  # True: add catchment titles to subpanels

            # -------------------------------------------------------------------------
            # Customize plots
            #
            usetex = False

            # Main plot
            nrow        = 6           # # of rows of subplots per figure
            ncol        = 1           # # of columns of subplots per figure
            hspace      = 0.04         # x-space between subplots
            vspace      = 0.06        # y-space between subplots
            right       = 0.9         # right space on page
            textsize    = 10           # standard text size
            dxabc       = 0.3         # % of (max-min) shift to the right from left y-axis for a,b,c,... labels
            # dyabc       = -13       # % of (max-min) shift up from lower x-axis for a,b,c,... labels
            dyabc       = 2.0         # % of (max-min) shift up from lower x-axis for a,b,c,... labels
            dxsig       = 0.01        # % of (max-min) shift to the right from left y-axis for signature
            dysig       = 0.01       # % of (max-min) shift up from lower x-axis for signature
            dxtit       = 0           # % of (max-min) shift to the right from left y-axis for title
            dytit       = 1.3         # % of (max-min) shift up from lower x-axis for title

            lwidth      = 1.0         # linewidth
            elwidth     = 1.0         # errorbar line width
            alwidth     = 0.5         # axis line width
            glwidth     = 0.5         # grid line width
            msize       = 3.0         # marker size
            mwidth      = 1.0         # marker edge width
            mcol1       = '0.0'       # primary marker colour
            mcol2       = '0.4'                     # secondary
            mcol3       = '0.0' # third
            mcols       = [color.colours('blue'), color.colours('red'), color.colours('gray'), '0.7', '0.7', '1.0']
            lcol1       = color.colours('blue')   # primary line colour
            lcol2       = '0.0'
            lcol3       = '0.0'
            lcols       = ['None', 'None', 'None', 'None', 'None', '0.0']
            hatches     = [None, None, None, None, None, '//']

            # Legend
            llxbbox     = 0.7           # x-anchor legend bounding box
            llybbox     = 0.0         # y-anchor legend bounding box
            llrspace    = 0.          # spacing between rows in legend
            llcspace    = 1.0         # spacing between columns in legend
            llhtextpad  = 0.4         # the pad between the legend handle and text
            llhlength   = 1.5         # the length of the legend handles
            frameon     = False       # if True, draw a frame around the legend. If None, use rc

            # PNG
            dpi         = 600         # 150 for testing
            transparent = False
            bbox_inches = 'tight'
            pad_inches  = 0.035

            # Clock options
            ymax = 0.6
            ntextsize   = 'medium'       # normal textsize
            # modules
            bmod        = 0.5            # fraction of ymax from center to start module colours
            alphamod    = 0.7            # alpha channel for modules
            fwm         = 0.05           # module width to remove at sides
            ylabel1     = 1.15           # position of module names
            ylabel2     = 1.35           # position of class names
            mtextsize   = 'large'        # 1.3*textsize # textsize of module labels
            # bars
            bpar        = 0.4            # fraction of ymax from center to start with parameter bars
            fwb         = [0.7,0.4,0.3]  # width of bars
            plwidth     = 0.5
            # parameters in centre
            bplabel     = 0.1            # fractional distance of ymax of param numbers in centre from 0-line
            ptextsize   = 'medium'       # 'small' # 0.8*textsize # textsize of param numbers in centre
            # yaxis
            space4yaxis = 2              # space for y-axis (integer)
            ytextsize   = 'medium'       # 'small' # 0.8*textsize # textsize of y-axis
            sig         = 'J Mai' # sign the plot

            import matplotlib as mpl
            from matplotlib.patches import Rectangle, Circle, Polygon
            from mpl_toolkits.basemap import Basemap
            import matplotlib.pyplot as plt

            plt.close('all')
            mpl.use('TkAgg')

            fgcolor = 'black'
            bgcolor = 'white'


            # colors
            if dobw:
                c = np.linspace(0.2, 0.85, nmod)
                c = np.ones(nmod)*0.7
                c = [ str(i) for i in c ]
                ocean_color = '0.1'
            else:
                # c = [(165./255.,  0./255., 38./255.), # interception
                #      (215./255., 48./255., 39./255.), # snow
                #      (244./255.,109./255., 67./255.), # soil moisture
                #      (244./255.,109./255., 67./255.), # soil moisture
                #      (253./255.,174./255., 97./255.), # direct runoff
                #      (254./255.,224./255.,144./255.), # Evapotranspiration
                #      (171./255.,217./255.,233./255.), # interflow
                #      (116./255.,173./255.,209./255.), # percolation
                #      ( 69./255.,117./255.,180./255.), # routing
                #      ( 49./255., 54./255.,149./255.)] # geology
                c = get_brewer('rdylbu11', rgb=True)
                tmp = c.pop(5)   # rm yellow

                # use a colormap from Brewer module
                c         = color.get_brewer('gsdtol', rgb=True)[2:]
                cmap_gray = mpl.colors.ListedColormap(c)

                #c.insert(2,c[2]) # same colour for both soil moistures
                ocean_color = (151/256., 183/256., 224/256.)

                cc = color.get_brewer('dark_rainbow_256', rgb=True)
                cc = cc[::-1] # reverse colors
                cmap = mpl.colors.ListedColormap(cc)

                # green-pink colors
                cc = color.get_brewer('piyg10', rgb=True)
                cmap = mpl.colors.ListedColormap(cc)

                # reds
                cc = color.get_brewer('reds9', rgb=True)[2:]
                cmap = mpl.colors.ListedColormap(cc)


                
            if (outtype == 'pdf'):
                mpl.use('PDF') # set directly after import matplotlib
                from matplotlib.backends.backend_pdf import PdfPages
                # Customize: http://matplotlib.sourceforge.net/users/customizing.html
                mpl.rc('ps', papersize='a4', usedistiller='xpdf') # ps2pdf
                mpl.rc('figure', figsize=(10.97,11.69)) # adjusted # figsize=(10.97,11.69)) # a4 portrait
                if usetex:
                    mpl.rc('text', usetex=True)
                    if not serif:
                        #   r'\usepackage{helvet}',                             # use Helvetica
                        mpl.rcParams['text.latex.preamble'] = ( r'\usepackage[math,lf,mathtabular,footnotefigures]{MyriadPro}' + # use MyriadPro font
                                                                r'\renewcommand{\familydefault}{\sfdefault}' +                   # normal text font is sans serif
                                                                r'\figureversion{lining,tabular}' +
                                                                r'\usepackage{wasysym}' )                                        # for permil symbol (load after MyriadPro)
                    else:
                        mpl.rcParams['text.latex.preamble'] = r'\usepackage{wasysym}'                     # for permil symbol
                else:
                    # mpl.rc('font',**{'family':'sans-serif','sans-serif':['Helvetica']})
                    # mpl.rc('font',**{'family':'serif','serif':['times']})
                    mpl.rcParams['font.family'] = 'DejaVu Sans'
                mpl.rc('text.latex') #, unicode=True)
            elif (outtype == 'png'):
                mpl.use('Agg') # set directly after import matplotlib
                mpl.rc('figure', figsize=(10.97,11.69)) # a4 portrait
                if usetex:
                    mpl.rc('text', usetex=True)
                else:
                    #mpl.rc('font',**{'family':'sans-serif','sans-serif':['Helvetica']})
                    mpl.rc('font',**{'family':'serif','serif':['times']})
                mpl.rc('text.latex') #, unicode=True)
                mpl.rc('savefig', dpi=dpi, format='png')

            mpl.rc('text.latex') #, unicode=True)
            mpl.rc('font', size=textsize)
            mpl.rc('path', simplify=False) # do not remove
            # print(mpl.rcParams)
            mpl.rc('axes', linewidth=alwidth, edgecolor=fgcolor, facecolor=bgcolor, labelcolor=fgcolor)
            mpl.rc('figure', edgecolor=bgcolor, facecolor='grey')
            mpl.rc('grid', color=fgcolor)
            mpl.rc('lines', linewidth=lwidth, color=fgcolor)
            mpl.rc('patch', edgecolor=fgcolor)
            mpl.rc('savefig', edgecolor=bgcolor, facecolor=bgcolor)
            mpl.rc('patch', edgecolor=fgcolor)
            mpl.rc('text', color=fgcolor)
            mpl.rc('xtick', color=fgcolor)
            mpl.rc('ytick', color=fgcolor)

            t1 = time.time()

            ifig = 0

            if not(os.path.exists(os.path.join(outputpath,'trends'))):
                os.mkdir(os.path.join(outputpath,'trends'))

            if (iouttype == 'pdf'):
                # print('Plot PDF ', pdffile)
                pdffile = os.path.join(outputpath,'trends','trend_concentrations_{}_lag={}_maxnodata={}_alpha={}.{}'.format(station,str(nlag),str(max_years_no_data),str(alpha),outtype))
                pdf_pages = PdfPages(pdffile)
            elif (iouttype == 'png'):
                pngfile = os.path.join(outputpath,'trends','trend_concentrations_{}_lag={}_maxnodata={}_alpha={}.{}'.format(station,str(nlag),str(max_years_no_data),str(alpha),outtype))
                #print('Plot PNG ', pngfile)
            else:
                print('Plot X')
            # figsize = mpl.rcParams['figure.figsize']

            ifig += 1
            iplot = 0
            # print('Plot - Fig ', ifig)
            fig = plt.figure(ifig)

            
            for inutrient_type,nutrient_type in enumerate(nutrient_types):

                # -----------------------------------------
                # Time series plot of concentrations and derived trends with various methods
                # -----------------------------------------
                iplot += 1

                # [left, bottom, width, height]
                pos = [0.2,0.7-(inutrient_type*0.29)+0.145,0.5,0.125]
                sub = fig.add_axes(pos,frameon=True)

                # plot observations
                if station in list(station_annual_mean[nutrient_type].keys()):
                    imarker = 'o'
                    icolor  = 'gray'
                    xx = list(station_annual_mean[nutrient_type][station].keys())
                    yy = list(station_annual_mean[nutrient_type][station].values())

                    if np.sum( np.isnan(list(station_annual_mean[nutrient_type][station].values())) )<=max_years_no_data:  # at most 2 years with missing data
                        sub.plot(xx, yy, marker=imarker, markersize=2.0,
                                 color=icolor, markerfacecolor=icolor, markeredgecolor=icolor,
                                 markeredgewidth=0.5, alpha=0.7, linewidth=lwidth, zorder = 400,
                                 label=str2tex(nutrient_type.title(),usetex=usetex)
                             )

                    for itrend,trend in enumerate(trends[nutrient_type]):

                        if station in list(trends[nutrient_type][itrend].keys()):

                            if np.sum( np.isnan(list(station_annual_mean[nutrient_type][station].values())) )<=max_years_no_data:  # at most 2 years with missing data
                            
                                txx = xx
                                tyy = [ trends[nutrient_type][itrend][station]['slope'] * iyear + trends[nutrient_type][itrend][station]['intercept'] for iyear in range(len(xx)) ]

                                iitrend = trends[nutrient_type][itrend][station]['trend']
                                ilabel = 'Mann-Kendall '+trends_str[itrend].replace('trend_','trend (').replace('_','-').title()+')'

                                if iitrend == 'no trend':
                                    icolor = '0.3'
                                elif iitrend == 'increasing':
                                    icolor = color.colours('red')
                                elif iitrend == 'decreasing':
                                    icolor =  color.colours('blue')                 
                                else:
                                    raise ValueError('Trend {} not known!'.format(iitrend))

                                if trends_str[itrend] == 'trend_original':
                                    lstyle = '-'
                                elif trends_str[itrend] == 'trend_hamed_rao':
                                    lstyle = '--'
                                elif trends_str[itrend] == 'trend_hamed_rao_detrend':
                                    lstyle = '--'
                                elif trends_str[itrend] == 'trend_hamed_rao_nanacf':
                                    lstyle = '--'
                                elif trends_str[itrend] == 'trend_yue_wang':
                                    lstyle = ':'
                                else:
                                    raise ValueError('Trend method {} not known!'.format(trends_str[itrend]))

                                sub.plot(txx, tyy, 
                                         color=icolor,
                                         alpha=0.7, linewidth=lwidth, linestyle=lstyle, zorder = 400,
                                         label=str2tex(ilabel,usetex=usetex)
                                     )

                    # legend
                    ll = plt.legend(frameon=frameon, ncol=1, bbox_to_anchor=(llxbbox,llybbox), loc='lower center',
                                       scatterpoints=1, numpoints=1,
                                       labelspacing=llrspace, columnspacing=llcspace, handletextpad=llhtextpad, handlelength=llhlength)
                    plt.setp(ll.get_texts(), fontsize='small')

                # -----------------------------------------
                # Autocorrelation function (ACF) plot for Hamed-Rao and Yue-Wang
                # -----------------------------------------
                iplot += 1

                # [left, bottom, width, height]
                pos = [0.2,0.7-(inutrient_type*0.29)+0.00,0.5,0.125]
                sub = fig.add_axes(pos,frameon=True)

                # plot observations
                if station in list(station_annual_mean[nutrient_type].keys()):

                    for itrend,trend in enumerate(trends[nutrient_type]):

                        if itrend > 0: # dont do "original"

                            if station in list(trends[nutrient_type][itrend].keys()):

                                if np.sum( np.isnan(list(station_annual_mean[nutrient_type][station].values())) )<=max_years_no_data:  # at most 2 years with missing data

                                    xx = np.arange(len( trends[nutrient_type][itrend][station]['acf_1'] ))
                                    yy = trends[nutrient_type][itrend][station]['acf_1']

                                    iitrend = trends[nutrient_type][itrend][station]['trend']
                                    ilabel = 'Mann-Kendall '+trends_str[itrend].replace('trend_','trend (').replace('_','-').title()+')'

                                    if itrend == 1:
                                        icolor = '0.3'
                                    elif itrend == 2:
                                        icolor = '0.6'
                                    elif itrend == 3:
                                        icolor = '0.9' 
                                    else:
                                        raise ValueError('Trend type {} not known!'.format(itrend))

                                    sub.plot(xx, yy, 
                                             color=icolor,
                                             alpha=0.7, linewidth=lwidth, zorder = 400,
                                             label=str2tex(ilabel,usetex=usetex)
                                         )

                    if station in list(trends[nutrient_type][itrend].keys()):
                        
                        # reference lines
                        nn = np.sum( ~np.isnan(list(station_annual_mean[nutrient_type][station].values())) )
                        txx = np.arange(nn)
                        tyy1 = np.zeros(nn)                        # 0.0 reference line
                        tyy2 = np.ones(nn) * (0 + norm.ppf(1 - alpha / 2)) / np.sqrt(nn)   # see "interval" in Hamed-Rao (+/- 1.96/SQRT(n)) and 
                        tyy3 = np.ones(nn) * (0 - norm.ppf(1 - alpha / 2)) / np.sqrt(nn)   # see https://otexts.com/fpp2/wn.html#wn stating ~ +/- 2/SQRT(n)
                        sub.plot( txx, tyy1, color='0.1', alpha=0.7, linewidth=lwidth/2, linestyle='-',  zorder = 100 )
                        sub.plot( txx, tyy2, color='0.1', alpha=0.7, linewidth=lwidth/2, linestyle='--', zorder = 100 )
                        sub.plot( txx, tyy3, color='0.1', alpha=0.7, linewidth=lwidth/2, linestyle='--', zorder = 100 )

                    # legend
                    ll = plt.legend(frameon=frameon, ncol=1, bbox_to_anchor=(llxbbox,1-llybbox), loc='upper center',
                                       scatterpoints=1, numpoints=1,
                                       labelspacing=llrspace, columnspacing=llcspace, handletextpad=llhtextpad, handlelength=llhlength)
                    plt.setp(ll.get_texts(), fontsize='small')


            if (iouttype == 'pdf'):
                pdf_pages.savefig(fig)
                plt.close(fig)
            elif (iouttype == 'png'):
                fig.savefig(pngfile, transparent=transparent, bbox_inches=bbox_inches, pad_inches=pad_inches, dpi=dpi)
                plt.close(fig)


            # -------------------------------------------------------------------------
            # Finished
            #

            if (iouttype == 'pdf'):
                pdf_pages.close()
            elif (iouttype == 'png'):
                pass
            else:
                plt.show()

            t2    = time.time()
            # strin = '[m]: '+astr((t2-t1)/60.,1) if (t2-t1)>60. else '[s]: '+astr(t2-t1,0)
            # print('Time ', strin)

            if (iouttype == 'pdf'):
                print('Wrote trend for station {} ({} of {}): {}'.format(station,istation+1,len(stations_all),pdffile))
            elif (iouttype == 'png'):
                print('Wrote trend for station {} ({} of {}): {}'.format(station,istation+1,len(stations_all),pngfile))


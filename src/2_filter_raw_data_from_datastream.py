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

# original script was provided by Meghan McLeod (DataStream; Jan 18, 2024)
#
# pyenv activate env-3.10.13
# python 2_filter_raw_data_from_datastream.py




import os
import sys
import datetime


source          = 'offline'   # data have been downloaded with script "1_download_raw_data_from_dataset.py"
version_offline = '20240117'  #'20240117' # when were data downloaded? name of folder in "offline_data";
versions_offline = ['20240117','20250808']

# name of subfolder for filtered data
subfoldername = '{:04d}{:02d}{:02d}'.format(datetime.datetime.today().year,datetime.datetime.today().month,datetime.datetime.today().day)
subfolderpath = os.path.join('..','data','step_2_filtered_data',subfoldername)

if not(os.path.exists(subfolderpath)):
    os.mkdir(subfolderpath)



# -----------------------
# add subolder scripts/lib to search path
# -----------------------
dir_path = os.path.dirname(os.path.realpath(__file__))
sys.path.append(dir_path+'/lib')

import argparse
import requests
import json
import numpy as np
from pathlib import Path
import csv
import pandas as pd

# to create plots
import matplotlib as mpl
import matplotlib.pyplot as plt
plt.close('all')
mpl.use('Agg')
import matplotlib.dates as mdates
import matplotlib.patches as mpatches

silent = True


def data_unit_conversion(data):

    ndata = len(data)
    for idata in range(ndata):

        data[idata]['ResultValue'] = float(data[idata]['ResultValue'])

        # ---------------------------
        # UNIT
        # ---------------------------
        if data[idata]['ResultUnit'] != "mg/L":
            if (data[idata]['ResultUnit'] == "ug/L"):
                data[idata]['ResultValue'] /= 1000.
                data[idata]['ResultUnit'] = "mg/L"
            elif (data[idata]['ResultUnit'] == "ug/m3"):
                data[idata]['ResultValue'] /= 1000000.
                data[idata]['ResultUnit'] = "mg/L"
            elif (data[idata]['ResultUnit'] == "ppm"):
                data[idata]['ResultValue'] *= 1.
                data[idata]['ResultUnit'] = "mg/L"
            elif (data[idata]['ResultUnit'] == "ppb"):
                data[idata]['ResultValue'] /= 1000.
                data[idata]['ResultUnit'] = "mg/L"
            elif (data[idata]['ResultUnit'] == "umol/L"):
                if (variable == "Orthophosphate") or (variable == "Soluble Reactive Phosphorus (SRP)") or (variable == "Total Phosphorus, mixed forms"):
                    if data[idata]['MethodSpeciation'] == 'as PO4':
                        data[idata]['ResultValue'] *= (94.971 / 1000.)    # 94.971 g/mol. as PO4
                    elif data[idata]['MethodSpeciation'] == 'as P':
                        data[idata]['ResultValue'] *= (30.97 / 1000.)     # 30.97  g/mol. as P
                    elif data[idata]['MethodSpeciation'] == '':
                        data[idata]['ResultValue'] = -9999.0              # is empty --> negative values will be filtered in filter #8
                    else:
                        raise ValueError('Not sure how to convert unit into mg/L for P variable.')
                    data[idata]['ResultUnit'] = "mg/L"
                elif (variable == "Total Nitrogen, mixed forms") or (variable == "Nitrite") or (variable == "Nitrate") or (variable == "Inorganic nitrogen (nitrate and nitrite)"):
                    if data[idata]['MethodSpeciation'] == 'as NO2':
                        data[idata]['ResultValue'] *= (46.005 / 1000.)     # 46.005  g/mol. as NO2
                    elif data[idata]['MethodSpeciation'] == 'as NO3':
                        data[idata]['ResultValue'] *= (62.004 / 1000.)     # 62.004  g/mol. as NO3
                    elif data[idata]['MethodSpeciation'] == 'as N':
                        data[idata]['ResultValue'] *= (14.0067 / 1000.)    # 14.0067 g/mol. as N
                    elif data[idata]['MethodSpeciation'] == '':
                        data[idata]['ResultValue'] = -9999.0               # is empty --> negative values will be filtered in filter #8
                    else:
                        raise ValueError('Not sure how to convert unit into mg/L for N variable. ResultUnit={}. MethodSpeciation={}'.format(data[idata]['ResultUnit'],data[idata]['MethodSpeciation']))
                    data[idata]['ResultUnit'] = "mg/L"
                else:
                    raise ValueError("Unit {} observed for variable {}. Conversion not implemented.".format(data[idata]['ResultUnit'], variable))
            elif (data[idata]['ResultUnit'] == "mmol/L"):
                if (variable == "Orthophosphate") or (variable == "Soluble Reactive Phosphorus (SRP)") or (variable == "Total Phosphorus, mixed forms"):
                    if data[idata]['MethodSpeciation'] == 'as PO4':
                        data[idata]['ResultValue'] *= (94.971 / 1000. / 1000.)    # 94.971 g/mol. as PO4
                    elif data[idata]['MethodSpeciation'] == 'as P':
                        data[idata]['ResultValue'] *= (30.97 / 1000. / 1000.)     # 30.97  g/mol. as P
                    elif data[idata]['MethodSpeciation'] == '':
                        data[idata]['ResultValue'] = -9999.0                      # is empty --> negative values will be filtered in filter #8
                    else:
                        raise ValueError('Not sure how to convert unit into mg/L for P variable. ResultUnit={}. MethodSpeciation={}'.format(data[idata]['ResultUnit'],data[idata]['MethodSpeciation']))
                    data[idata]['ResultUnit'] = "mg/L"
                elif (variable == "Total Nitrogen, mixed forms") or (variable == "Nitrite") or (variable == "Nitrate") or (variable == "Inorganic nitrogen (nitrate and nitrite)"):
                    if data[idata]['MethodSpeciation'] == 'as NO2':
                        data[idata]['ResultValue'] *= (46.005 / 1000. / 1000.)     # 46.005  g/mol. as NO2
                    elif data[idata]['MethodSpeciation'] == 'as NO3':
                        data[idata]['ResultValue'] *= (62.004 / 1000. / 1000.)     # 62.004  g/mol. as NO3
                    elif data[idata]['MethodSpeciation'] == 'as N':
                        data[idata]['ResultValue'] *= (14.0067 / 1000. / 1000.)    # 14.0067 g/mol. as N
                    elif data[idata]['MethodSpeciation'] == '':
                        data[idata]['ResultValue'] = -9999.0                       # is empty --> negative values will be filtered in filter #8
                    else:
                        raise ValueError('Not sure how to convert unit into mg/L for N variable.')
                    data[idata]['ResultUnit'] = "mg/L"
                else:
                    raise ValueError("Unit {} observed for variable {}. Conversion not implemented.".format(data[idata]['ResultUnit'], variable))
            else:
                raise ValueError("Unknown unit found: {}".format(data[idata]['ResultUnit']))

    return data

def data_unify_speciation(data,ignore_unknown=False):

    ndata = len(data)
    for idata in range(ndata):

        # ---------------------------
        # MethodSpeciation
        # ---------------------------
        if data[idata]['MethodSpeciation'] == "as N":
            data[idata]['ResultValue'] *= 1.0
            data[idata]['MethodSpeciation'] = "as N"
        elif data[idata]['MethodSpeciation'] == "as NO2":
            data[idata]['ResultValue']      *= 0.304
            data[idata]['MethodSpeciation'] = "as N"
        elif data[idata]['MethodSpeciation'] == "as NO3":
            data[idata]['ResultValue']      *= 0.225
            data[idata]['MethodSpeciation'] = "as N"
        elif data[idata]['MethodSpeciation'] == "as P":
            data[idata]['ResultValue']      *= 1.0
            data[idata]['MethodSpeciation'] = "as P"
        elif data[idata]['MethodSpeciation'] == "as PO4":
            data[idata]['ResultValue']      *= 0.326
            data[idata]['MethodSpeciation'] = "as P"
        else:
            if not(ignore_unknown):
                raise ValueError("MethodSpeciation is something that is not implemented: '{}'".format(data[idata]['MethodSpeciation']))

    return data

# see all variables in tab "CharacteristicName LOOKUP" in Excel file "DataStream Upload Template 2.8.xlsb"
# https://datastreamorg.sharepoint.com/:x:/s/Datastream/EXSHilAnGzxBguetm0SYBFMBi09Gj6knQNjlkx5LZfG8rA
variables = [ #
              #
              #                                           # MethodSpeciation
              # ## "Organic phosphorus",                    # as P                         # has no datapoints for filtered/unfiltered
              "Soluble Reactive Phosphorus (SRP)",        # as P or PO4 * 0.326 = as P
              "Orthophosphate",                           # as P or PO4 * 0.326 = as P
              "Total Phosphorus, mixed forms",            # as P or PO4 * 0.326 = as P
              #
              "Inorganic nitrogen (ammonia, nitrate and nitrite)",  # as N    ------> Nandita/Kim "dont do this one anymore" (Aug 25, 2025)
              "Organic Nitrogen",                                    # as N
              "Total Nitrogen, mixed forms",                         # as N
              "Nitrite",                                             # as N or NO2 * 0.304 = as N
              "Inorganic nitrogen (nitrate and nitrite)",            # as N   
              "Nitrate",                                             # as N or NO3 * 0.225 = as N
              ]


# see here:
# https://datastream.org/en-ca/documentation/nutrient-data-guidance
ResultSampleFraction_types = [ #
                               "filtered",
                               "filtered, lab",
                               "filtered, field",
                               "unfiltered",
                               #"non-filterable (particle)",
                               "dissolved",
                               #"unspecified",
                               "total",
                               #"suspended"
                            ]

ResultDetectionCondition_types = ['',
                                  '(Recovered)',                                        # we are setting this --> ResultValue was originally 0.0  but now at detection limit value
                                  'Above Detection/Quantification Limit',
                                  'Below Detection/Quantification Limit',
                                  'Below Detection/Quantification Limit (Recovered)',   # we are setting this --> they were originally below but now valid at detection limit value
                                  'Detected Not Quantified',
                                  'Not Detected',
                                  'Not Reported',
                                  'Unable to Measure',
                                  'Present Below Quantification Limit',
                                  None]

ResultUnit_types       = ["mg/L", "ug/L", "ug/m3", "ppm", "ppb", "umol/L", "mmol/L"] # discard: None, 'None', "L", "mg/g", "mg/kg", "ug/g", "%"
ResultStatusID_notypes = ['rejected']                                                # accept: None, 'accepted', 'final', 'validated', 'preliminary', 
ResultValueType_types  = ['actual']                                                  # discard: 'blank corrected', 'calculated', 'control adjusted', 'estimated'
MethodSpeciation_types = ['as N', 'as NO2', 'as NO3', 'as P', 'as PO4']

# all
MonitoringLocationType_types_all = [ 'Lake/Pond', 'Atmosphere', 'Canal Drainage',
                                     'Canal Irrigation', 'Canal Transport', 'Estuary',
                                     'Great Lake', 'Lake/Pond', 'Ocean', 'Pond-Stormwater',
                                     'Reservoir', 'River/Stream', 'Storm Sewer', 'Spring',
                                     'Unspecified', 'Wetland']
# keep but not use
# MonitoringLocationType_types = [    'Pond-Stormwater',
#                                     'Reservoir',
#                                     'Wetland']
# use for LSTM
MonitoringLocationType_types = ['River/Stream']
MonitoringLocationType_count = [ 0 for ii in range(len(MonitoringLocationType_types_all)) ]

# date range
daterange_start = '1980-01-01'
daterange_end   = '2018-12-31'
daterange_end   = '2025-12-31'

DOI = []

for variable in variables:

    print("")
    print("Working on variable: {}".format(variable))

    if source == 'offline':

        data_loc = {}
        for version_offline in versions_offline:
            
            # read csv file to a list of dictionaries
            filename = os.path.join('..','data','step_1_offline_data',version_offline,'Locations_for_variable_'+variable.replace(' ','_')+'.csv')

            if Path(filename).exists():
                with open(filename, 'r') as ff:
                    csv_reader = csv.DictReader(ff)
                    data = [row for row in csv_reader]

                if len( data_loc ) == 0:
                    data_loc = { 'value': data }
                else:
                    data_loc = { 'value': data_loc['value'] + data }
            else:
                raise ValueError('File {} not found.'.format(filename))
                # data_loc = { 'value': [] }

    else:
        raise ValueError('Source type not implemented. Needs to be one of ["offline"]')

    IDs = [ idata_loc['Id'] for idata_loc in data_loc['value'] ]

    # in new version of Datastream locations can appear multiple times
    # --> make them unique
    IDs_unique = list(np.unique(IDs))
    tmp = []
    for ii in IDs_unique:
        tmp.append( data_loc['value'][IDs.index(ii)] )
    data_loc['value'] = tmp
    IDs = IDs_unique

    # number of stations
    nstations = len(data_loc['value'])
    print("Number of stations downloaded from DataStream: {}".format(nstations))

    if nstations == 0:
        print('No data found on DataStream')
        continue
        raise ValueError('No data found on DataStream')

    for idata_loc in data_loc['value']:
        if not(idata_loc['MonitoringLocationType'] in MonitoringLocationType_types_all):
            raise ValueError("MonitoringLocationType is {} not found in MonitoringLocationType_types!".format(idata_loc['MonitoringLocationType']))
        else:
            idx = MonitoringLocationType_types_all.index(idata_loc['MonitoringLocationType'])
            MonitoringLocationType_count[idx] += 1
    print("MonitoringLocationType_count:")
    for ii in range(len(MonitoringLocationType_count)):
        if (MonitoringLocationType_count[ii] > 0):
            print("   {:20s}: {:6d} ({:3.1f}%)".format(MonitoringLocationType_types_all[ii],MonitoringLocationType_count[ii],MonitoringLocationType_count[ii]/np.sum(MonitoringLocationType_count)*100.))

    #stop
    # continue

    # -------------------------------
    # get observations
    # -------------------------------

    filename = os.path.join('..','data','step_2_filtered_data',subfoldername,variable.replace(',','').replace(' ','_')+"_tmp.json")
    if True: #not(os.path.exists(filename)):

        if source == 'offline':

            data = {}
            for version_offline in versions_offline:

                # read csv file to a list of dictionaries
                filename_in = os.path.join('..','data','step_1_offline_data',version_offline,'Observations_for_variable_'+variable.replace(' ','_')+'.csv')
            
                if Path(filename_in).exists():
                    with open(filename_in, 'r') as ff:
                        csv_reader = csv.DictReader(ff)
                        #data = [row for row in csv_reader]   # this does not handle awkward duplicate entries
                        #data = {row['Id']: row for row in csv_reader} # this avoid duplicates (by 'Id') --> uses last entry
                        for row in csv_reader:
                            if not(row['Id'] in data.keys()):
                                data[row['Id']] = row
                            #else:
                            #    print('WARNING: duplicate observation found. Id: {}'.format(row['Id']))
                else:
                    raise ValueError('File {} not found.'.format(filename_in))
                    
            data_rec = { 'value': [ data[ii] for ii in data ] }

        else:
            raise ValueError('Source type not implemented. Needs to be one of ["download", "offline"]')

        ndata = len(data_rec['value'])
        only_data_with_obs = data_rec['value']

        with open(filename, 'w', encoding='utf-8') as ff:
            json.dump(only_data_with_obs, ff, ensure_ascii=False, indent=4)
        print("Wrote data to: {}".format(filename))

    else: 

        print("Read data from: {}".format(filename))
        with open(filename, 'r', encoding='utf-8') as ff:
            only_data_with_obs = json.load(ff)

    # ------------------
    # get some details about detection methods and limits
    # ------------------

    df = pd.DataFrame([ [ii['ResultAnalyticalMethodName'],ii['ResultDetectionQuantitationLimitMeasure'],ii['ResultDetectionQuantitationLimitUnit'],ii['MethodSpeciation']]
                            for ii in only_data_with_obs if not( #ii['ResultDetectionQuantitationLimitUnit']=='' and
                                                                 ii['ResultDetectionQuantitationLimitMeasure']=='') ],
                          columns=['ResultAnalyticalMethodName','ResultDetectionQuantitationLimitMeasure','ResultDetectionQuantitationLimitUnit','MethodSpeciation']
                          ).sort_values(by='ResultAnalyticalMethodName').reset_index(drop=True)

    
    # # save to CSV
    # filename = 'detection_limit_info_{}.csv'.format(variable.replace(',','').replace(' ','_')) 
    # df.to_csv(filename, index=False)  # index=False avoids writing the row numbers
    # print("Wrote: {}".format(filename))

    # methods
    methods  = np.unique(df['ResultAnalyticalMethodName'])

    # create plot per method
    data_quant_limit = {}
    for method in methods:

        df_select = df[df['ResultAnalyticalMethodName']==method]

        # standardize such that unit conversion and speciation conversion can happen
        df_select = df_select.rename(columns = {
            'ResultDetectionQuantitationLimitMeasure':'ResultValue',
            'ResultDetectionQuantitationLimitUnit': 'ResultUnit',
            'MethodSpeciation': 'MethodSpeciation'
                            }
                 )
        # filter only allowed units
        df_select = df_select[df_select['ResultUnit'].isin(ResultUnit_types)]

        # make this list of dictionaries
        df_select = df_select.to_dict(orient='records')

        # convert units
        df_select = data_unit_conversion(df_select)

        # convert speciation
        df_select = data_unify_speciation(df_select,ignore_unknown=True)

        # save to plot
        data_quant_limit[method] = df_select

    # plot settings
    textsize    = 14          # standard text size
    msize       = 5           # marker size
    lwidth      = 1.5         # linewidth
    alwidth     = 1.0         # axis line width
    dpi         = 100         # dpi=100 --> filesize 220kB, dpi=600 --> filesize 1.8MB
    ifig        = 0           # initialize counter
    transparent = False
    bbox_inches = 'tight'
    pad_inches  = 0.035
    #mpl.use('Agg') # set directly after import matplotlib
    mpl.rc('figure', figsize=(8.27,11.69)) # a4 portrait
    mpl.rc('font',**{'family':'sans-serif','sans-serif':['Helvetica']})
    mpl.rc('text.latex') #, unicode=True)
    mpl.rc('savefig', dpi=dpi, format='png')
    mpl.rc('font', size=textsize)
    mpl.rc('lines', linewidth=lwidth, color='black')
    mpl.rc('axes', linewidth=alwidth, labelcolor='black')
    mpl.rc('path', simplify=False) # do not remove
    mpl.rcParams['axes.formatter.use_locale'] = True

    colors = [
        '#ffffff', #   0.00           - white
        '#98cbfe', #   0.10 -    0.50 - light blue
        '#0098fe', #   0.50 -    1.00 - medium blue
        '#222cff', #   1.00 -    2.50 - dark blue
        '#00fe65', #   2.50 -    5.00 - light green
        '#00cb00', #   5.00 -    7.50 - medium green
        '#009800', #   7.50 -   10.00 - green
        '#006500', #  10.00 -   15.00 - dark green
        '#fefe32', #  15.00 -   20.00 - yellow
        '#fecb00', #  20.00 -   25.00 - light orange
        '#fe9800', #  25.00 -   30.00 - orange
        '#fe6500', #  30.00 -   40.00 - dark orange
        '#fe0000', #  40.00 -   50.00 - red
        '#fe0098', #  50.00 -   75.00 - pink
        '#9832cb', #  75.00 -  100.00 - light purple
        '#650098', # 100.00 -  150.00 - purple
        '#989898'  # 150.00 -  250.00 - gray
        ]

    pngfile = os.path.join('..','data','step_2_filtered_data',subfoldername,'figures','detection_limit_info_{}.png'.format(variable.replace(',','').replace(' ','_')))
    os.makedirs(os.path.dirname(pngfile), exist_ok=True)

    # -------------------------------------------------------------------------
    # Create figure object
    # -------------------------------------------------------------------------
    ifig += 1
    iplot = 0
    if not(silent): print('     Plot - Fig ', ifig, ' ::  ',pngfile)
    fig = plt.figure(ifig)

    pwidth  = 0.5
    pheight = 0.2
    pdistx  = 0.10
    pdisty  = 0.06

    ncols = 3
    nrows = 50

    if len(methods) > ncols*nrows:
        raise ValueError('We have {} methods but can only plot {} panels.'.format(len(methods),ncols*nrows))

    # -------------------------------------------------------------------------
    # Create panel: one for each method
    # -------------------------------------------------------------------------
    for imethod,method in enumerate(methods):
        
        # histogram of values
        vals_to_plot = [ ii['ResultValue'] for ii in data_quant_limit[method] ]

        if len(vals_to_plot) > 0:
            
            iplot += 1

            sub    = fig.add_axes( [pwidth*(imethod%ncols-1),pheight*(nrows-imethod//ncols),pwidth-pdistx,pheight-pdisty] )  # [left, bottom, width, height]
            
            sub.hist(vals_to_plot, color='blue', edgecolor='blue')

            # Add labels and title
            if imethod//ncols == len(methods)//ncols:
                sub.set_xlabel('ResultDetectionQuantitationLimitMeasure [mg/L]')
            if imethod%ncols == 0:
                sub.set_ylabel('Frequency')
            if method == '':
                method_str = 'n/a'
            else:
                if len(method) > 50:
                    method_str = method[0:50]+'...'
                else:
                    method_str = method
            sub.text(0.5,1.0,method_str,
                         fontsize=textsize,
                         horizontalalignment="center",
                         verticalalignment="bottom",
                         transform=sub.transAxes)

            # median
            sub.text(0.95,0.95,'N = '+str(len(vals_to_plot)),
                         fontsize=textsize-2,
                         horizontalalignment="right",
                         verticalalignment="top",
                         transform=sub.transAxes)
            sub.text(0.95,0.85,'median = {:.5f}'.format(np.median(vals_to_plot)),
                         fontsize=textsize-2,
                         horizontalalignment="right",
                         verticalalignment="top",
                         transform=sub.transAxes)
            sub.text(0.95,0.75,'range = [{:.5f},{:.5f}]'.format(np.min(vals_to_plot),np.max(vals_to_plot)),
                         fontsize=textsize-2,
                         horizontalalignment="right",
                         verticalalignment="top",
                         transform=sub.transAxes)

            if iplot == 2:
                sub.text(0.5,1.2,variable,
                         fontsize=textsize+4,
                         horizontalalignment="center",
                         verticalalignment="bottom",
                         transform=sub.transAxes)

    fig.savefig(pngfile, transparent=transparent, bbox_inches=bbox_inches, pad_inches=pad_inches)
    plt.close(fig)

    # ------------------
    # get some details about speciations
    # ------------------
    count_speciations = { jj: 0 for jj in np.unique([ idata['MethodSpeciation'] for idata in only_data_with_obs ]) }
    for idata in only_data_with_obs:
        count_speciations[idata['MethodSpeciation']] += 1
    print('Method speciation for ALL raw datapoints (before any filtering; filter 0):')
    
    count_speciations_total = np.sum([ count_speciations[jj] for jj in count_speciations ])
    for jj in count_speciations:
        if jj == '':
            print('   {:20s}: {:8d} ({:>3.1f} %)'.format('[blank]',count_speciations[jj],count_speciations[jj]/count_speciations_total*100.))
        else:
            print('   {:20s}: {:8d} ({:>3.1f} %)'.format(jj,count_speciations[jj],count_speciations[jj]/count_speciations_total*100.))
    print('   {:20s}: {:8d} ({:>3.1f} %)'.format('TOTAL',count_speciations_total,100.))


    filename = os.path.join('..','data','step_2_filtered_data',subfoldername,variable.replace(',','').replace(' ','_')+"_obs.json")
    if True: #not(os.path.exists(filename)):
        count_obs = 0
        count_stations_w_obs = 0
        count_filter_type = np.array([ 0 for jj in range(len(ResultSampleFraction_types)) ])
        count_detection_cond_type = np.array([ 0 for jj in range(len(ResultDetectionCondition_types)) ])

        data_to_save = {'value': []}
        nfilters = 12
        nfilter_vals = [ 0  for ii in range(nfilters) ]
        for iistation,istation in enumerate(data_loc['value']):

            if (iistation % 100 == 0):
                print("    Working on station {:5d} of {:5d} ...  stations w/ obs = {:5d}   nobs = {}     type = {}".format(iistation,nstations,count_stations_w_obs,nfilter_vals,count_filter_type))  # count_obs

            if not(silent):
                print('-------------------')
                print(istation)
                print('-------------------')

            station_id = istation['Id']

            # filter 0: data of this station
            only_data_with_obs_istation0 = [ ii for ii in only_data_with_obs if ( (ii['LocationId'] == station_id) ) ]
            ifilter = 0
            nfilter_vals[ifilter] += len(only_data_with_obs_istation0)
            #print('filter {}: n={}'.format(ifilter,nfilter_vals[ifilter]))

            # filter 1: filter entries needed that are none
            only_data_with_obs_istation1 = [ ii for ii in only_data_with_obs_istation0 if ( not(ii['ResultValue']            is None)  and
                                                                                            not(ii['ResultValue']           == 'None') and
                                                                                            #not(ii['ResultValue']           == '')     and  # there are lots that are '' (mostly because BelowDetectionLimit)
                                                                                            not(ii['ResultUnit']             is None)  and
                                                                                            not(ii['ResultUnit']            == 'None') and
                                                                                            not(ii['ResultSampleFraction']   is None)  and  # there are lots with None
                                                                                            not(ii['ResultValueType']        is None)  and
                                                                                            not(ii['MethodSpeciation']       is None)
                                                                                ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation1)
            #print('filter {}: n={}'.format(ifilter,nfilter_vals[ifilter]))

            # filter 2: make sure ResultDetectionCondition is set to None or if set to BelowDetectionLimit use DetectionLimit to set Value and set ResultValues that are 0.0 to DetectionLimit
            for ii in only_data_with_obs_istation1:
                
                if ii['ResultDetectionCondition'] == 'Below Detection/Quantification Limit':

                    if ( (ii['ResultDetectionQuantitationLimitMeasure'] != '') and
                         (ii['ResultDetectionQuantitationLimitUnit']    != '') and
                         not(ii['ResultDetectionQuantitationLimitMeasure'] is None) and
                         not(ii['ResultDetectionQuantitationLimitUnit']    is None) ):
                        
                        # get detection limit
                        limit = ii['ResultDetectionQuantitationLimitMeasure']

                        # get detection limit unit
                        unit = ii['ResultDetectionQuantitationLimitUnit']

                        # set 'ResultValue' to detection limit
                        ii['ResultValue'] = float(limit)

                        # set 'ResultUnit' to detection limit
                        ii['ResultUnit'] = unit

                        # note that these are recovered from BelowDetectionLimit
                        ii['ResultDetectionCondition'] = 'Below Detection/Quantification Limit (Recovered)'

                if ii['ResultValue'] != '':
                    if float(ii['ResultValue']) == 0.0:

                        if ( (ii['ResultDetectionQuantitationLimitMeasure'] != '') and
                             (ii['ResultDetectionQuantitationLimitUnit']    != '') and
                             not(ii['ResultDetectionQuantitationLimitMeasure'] is None) and
                             not(ii['ResultDetectionQuantitationLimitUnit']    is None) ):
                            
                            # get detection limit
                            limit = ii['ResultDetectionQuantitationLimitMeasure']

                            # get detection limit unit
                            unit = ii['ResultDetectionQuantitationLimitUnit']

                            # set 'ResultValue' to detection limit
                            ii['ResultValue'] = float(limit)

                            # set 'ResultUnit' to detection limit
                            ii['ResultUnit'] = unit

                            # note that these are recovered from BelowDetectionLimit
                            ii['ResultDetectionCondition'] = '(Recovered)'

                count_detection_cond_type[ResultDetectionCondition_types.index(ii['ResultDetectionCondition'])] += 1
            
            if source == 'offline':
                only_data_with_obs_istation2 = [ ii for ii in only_data_with_obs_istation1 if ( (ii['ResultDetectionCondition']  is None) or
                                                                                                (ii['ResultDetectionCondition'] == '(Recovered)') or
                                                                                                (ii['ResultDetectionCondition'] == 'Below Detection/Quantification Limit (Recovered)') or
                                                                                                (ii['ResultDetectionCondition']  == '') ) ]
            else:
                only_data_with_obs_istation2 = [ ii for ii in only_data_with_obs_istation1 if ( (ii['ResultDetectionCondition']  is None) or
                                                                                                (ii['ResultDetectionCondition'] == '(Recovered)') or
                                                                                                (ii['ResultDetectionCondition'] == 'Below Detection/Quantification Limit (Recovered)') ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation2)
            #print('filter {}: n={}'.format(ifilter,nfilter_vals[ifilter]))

            # filter 3: make sure ResultStatusID is set to be Accepted, Final, Validated, or None
            only_data_with_obs_istation3 = [ ii for ii in only_data_with_obs_istation2 if ( not(ii['ResultStatusID'] in ResultStatusID_notypes) ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation3)
            #print('filter {}: n={}'.format(ifilter,nfilter_vals[ifilter]))

            # filter 4: make sure units will be convertible
            only_data_with_obs_istation4 = [ ii for ii in only_data_with_obs_istation3 if ( (ii['ResultUnit'] in ResultUnit_types) ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation4)

            only_data_with_obs_istation4_tmp = data_unit_conversion(only_data_with_obs_istation4)
            only_data_with_obs_istation4 = only_data_with_obs_istation4_tmp

            # filter 5: make sure ResultSampleFraction is one of the specified ones (e.g., 'filtered', 'unfiltered')
            only_data_with_obs_istation5 = [ ii for ii in only_data_with_obs_istation4 if (  (ii['ResultSampleFraction'].lower() in ResultSampleFraction_types) ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation5)

            # filter 6: make sure ResultValueType is one of the specified ones (i.e., 'actual')
            only_data_with_obs_istation6 = [ ii for ii in only_data_with_obs_istation5 if ( (ii['ResultValueType'].lower() in ResultValueType_types) ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation6)

            # filter 7: make sure MethodSpeciation is one of the specified ones (i.e., 'as N', 'as P', 'as NO2')
            only_data_with_obs_istation7 = [ ii for ii in only_data_with_obs_istation6 if ( (ii['MethodSpeciation'] in MethodSpeciation_types) ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation7)

            only_data_with_obs_istation7_tmp = data_unify_speciation(only_data_with_obs_istation7)
            only_data_with_obs_istation7 = only_data_with_obs_istation7_tmp

            # filter 8: make sure ResultValue is > 0.0
            
            # for ii in only_data_with_obs_istation7:
            #     if (float(ii['ResultValue']) <= 0.0):
            #         print("    >>> Detected observation less equal zero: ID={} value={}".format(ii['Id'],ii['ResultValue']))
            #         #stop
                    
            if source == 'offline':
                only_data_with_obs_istation8 = [ ii for ii in only_data_with_obs_istation7 if ( (float(ii['ResultValue']) > 0.0) ) ]
            else:
                only_data_with_obs_istation8 = [ ii for ii in only_data_with_obs_istation7 if ( (ii['ResultValue'] > 0.0) ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation8)

            # if len(only_data_with_obs_istation8) > 1:
            #     stop

            # filter 9: make sure MonitoringLocationType is one of the specified ones (i.e., 'River/Stream')
            station_info = [ [ ii for ii in data_loc['value'] if ii['Id'] == jj['LocationId'] ] for jj in only_data_with_obs_istation8 ]
            idx = [ ss[0]['MonitoringLocationType'] in MonitoringLocationType_types for ss in station_info ]
            only_data_with_obs_istation9 = list(np.array(only_data_with_obs_istation8)[idx])
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation9)

            # filter 10: make sure data points are all in date-range; if none, remove station
            only_data_with_obs_istation10 = [ ii for ii in only_data_with_obs_istation9
                                              if ( (ii['ActivityStartDate'] >= daterange_start) and (ii['ActivityStartDate'] <= daterange_end) ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation10)

            # # filter 11: make sure ResultValue is < mean + 6*std-dev (mean, std-dev derived for all datapoints)
            # # --> applied only at the end because mean/stddev calculation needs all data

            only_data_with_obs_istation11 = only_data_with_obs_istation10
            #ifilter += 1
            #nfilter_vals[ifilter] += len(only_data_with_obs_istation10)
            
            # if (iistation == len(data_loc['value'])-1):
            #     data_tmp = [ float(ii['ResultValue']) for ii in only_data_with_obs_istation10 ]
            #     mu = np.mean(data_tmp)
            #     sig = np.std(data_tmp)

            #     print("All observations:")
            #     print("   Mean:   {:.4f}".format(np.mean(data_tmp)))
            #     print("   Stddev: {:.4f}".format(np.std(data_tmp)))
            #     print("   p1:     {:.4f}".format(np.percentile(data_tmp, 1.0)))
            #     print("   p5:     {:.4f}".format(np.percentile(data_tmp, 5.0)))
            #     print("   p50:    {:.4f}".format(np.percentile(data_tmp,50.0)))
            #     print("   p95:    {:.4f}".format(np.percentile(data_tmp,95.0)))
            #     print("   p99:    {:.4f}".format(np.percentile(data_tmp,99.0)))
            #     print("   p99.9:  {:.4f}".format(np.percentile(data_tmp,99.9)))
            #     for istddev in [1,2,3,4,5,6,7,8,9,10,20,30,50]:
            #         ndata = np.sum(allval>(np.mean(allval)+istddev*np.std(allval)))
            #         print("   number of datapoints larger than mean + {:2d}*stddev:    {:5d}  ({:6.4f}% of datapoints)".format(istddev,ndata,ndata/count_all*100.))
                
            #     only_data_with_obs_istation11 = [ ii for ii in only_data_with_obs_istation10 if ( (float(ii['ResultValue']) < mu + 6*sig) ) ]
            # else:
            #     only_data_with_obs_istation11 = only_data_with_obs_istation10         
            # ifilter += 1
            # nfilter_vals[ifilter] += len(only_data_with_obs_istation11)

            # if len(only_data_with_obs_istation8) > 1:
            #     stop

            only_data_with_obs_istation = only_data_with_obs_istation11

            if len(only_data_with_obs_istation) != 0:

                if not(silent):
                    print("only_data_with_obs_istation = ",only_data_with_obs_istation)

                count_obs += len(only_data_with_obs_istation)
                count_stations_w_obs += 1

                if (count_obs != nfilter_vals[ifilter]):
                    raise ValueError('Not matching station counts. Should not happen.')

                count_filter_type += np.array([ [ ii['ResultSampleFraction'].lower() for ii in only_data_with_obs_istation ].count(ResultSampleFraction_types[jj]) for jj in range(len(ResultSampleFraction_types)) ])

                #print("ResultSampleFraction = ",[ ii['ResultSampleFraction'] for ii in only_data_with_obs_istation ])
                if ( np.sum(count_filter_type) != count_obs ):
                    print("")
                    print("ResultSampleFraction = ",[ ii['ResultSampleFraction'] for ii in only_data_with_obs_istation ])
                    raise ValueError("ResultSampleFraction Type not known! Please add to 'ResultSampleFraction_types'.")
                #stop

                # save station with observations
                tmp = istation
                tmp['observations'] = only_data_with_obs_istation
                data_to_save['value'].append(tmp)

            # save observations in record
            # data_loc['value'][iistation]['observations'] = only_data_with_obs_istation

        print("    Working on station {:5d} of {:5d} ...  stations w/ obs = {:5d}   nobs = {}     type = {}".format(iistation,nstations,count_stations_w_obs,nfilter_vals,count_filter_type))

                
        data_to_save2 = {'value': []}

        # filter 11: make sure ResultValue is < mean + 6*std-dev (mean, std-dev derived for all datapoints)
        # --> applied only at the end because mean/stddev calculation needs all data
        # (a) get mean and stddev of all observations
        max_data_thresh = 10000000000000.0  # used to be 100.0
        if (variable == 'Total Phosphorus, mixed forms') or (variable == 'Orthophosphate') or (variable == 'Soluble Reactive Phosphorus (SRP)'):
            data_tmp     = [ [ float(iobs['ResultValue']) for iobs in station['observations'] if float(iobs['ResultValue']) < max_data_thresh ] for station in data_to_save['value'] ]
            data_tmp_all = [ [ float(iobs['ResultValue']) for iobs in station['observations']                                                 ] for station in data_to_save['value'] ]
        elif (variable in ["Inorganic nitrogen (ammonia, nitrate and nitrite)",
                           "Organic Nitrogen",
                           "Total Nitrogen, mixed forms",
                           "Nitrite", "Inorganic nitrogen (nitrate and nitrite)",
                           "Nitrate"]):
            data_tmp     = [ [ float(iobs['ResultValue']) for iobs in station['observations'] if float(iobs['ResultValue']) < max_data_thresh ] for station in data_to_save['value'] ]
            data_tmp_all = [ [ float(iobs['ResultValue']) for iobs in station['observations']                                                 ] for station in data_to_save['value'] ]
        else:
            data_tmp     = [ [ float(iobs['ResultValue']) for iobs in station['observations']                                                 ] for station in data_to_save['value'] ]
            data_tmp_all = data_tmp
        data_tmp     = [ x for xs in data_tmp     for x in xs ]
        data_tmp_all = [ x for xs in data_tmp_all for x in xs ]
        print('Number of datapoints discarded .lt. {}: {}'.format(max_data_thresh, len(data_tmp_all)-len(data_tmp)))
                 
        mu  = np.mean(data_tmp)
        sig = np.std(data_tmp)
        sig_to_apply = 6

        med = np.mean(data_tmp)
        iqr = np.percentile(data_tmp,75)-np.percentile(data_tmp,25)
        iqr_to_apply = 6

        if count_stations_w_obs > 0:
            print("All observations:")
            print("   Mean:   {:.4f}".format(np.mean(data_tmp)))
            print("   Stddev: {:.4f}".format(np.std(data_tmp)))
            print("   Max:    {:.4f}".format(np.max(data_tmp)))
            for istddev in [1,2,3,4,5,6,7,8,9,10,20,30,50]:
                ndata = np.sum(data_tmp>(mu+istddev*sig))
                if (istddev == sig_to_apply):
                    extra_str = ' <<< this one is used/applied'
                else:
                    extra_str = ''
                print("   number of datapoints larger than mean + {:2d}*stddev:    {:5d}  ({:6.4f}% of datapoints)  {}".format(istddev,ndata,ndata/len(data_tmp)*100.,extra_str))
            print('   Note: (datapoints that are larger than max_threshold need to be added to these numbers)')

            print("All observations:")
            print("   Median:   {:.4f}".format(np.median(data_tmp)))
            print("   IQR:      {:.4f}".format(iqr))
            print("   Max:      {:.4f}".format(np.max(data_tmp)))
            for iiqr in [1,2,3,4,5,6,7,8,9,10,20,30,50]:
                ndata = np.sum(data_tmp>(med+iiqr*iqr))
                if (iiqr == iqr_to_apply):
                    extra_str = ' <<< this one is used/applied'
                else:
                    extra_str = ''
                print("   number of datapoints larger than median + {:2d}*IQR:    {:5d}  ({:6.4f}% of datapoints)  {}".format(iiqr,ndata,ndata/len(data_tmp)*100.,extra_str))
            print('   Note: (datapoints that are larger than max_threshold need to be added to these numbers)')

        count_stations_w_obs = 0
        count_filter_type = np.array([ 0 for jj in range(len(ResultSampleFraction_types)) ])
        nfilter_vals[11] = 0
        count_obs = 0
        nstations = len(data_to_save['value'])
        for station in data_to_save['value']:

            tmp = []
            for iobs in station['observations']:
                #if (float(iobs['ResultValue']) < mu+sig_to_apply*sig):
                if (float(iobs['ResultValue']) < med+iqr_to_apply*iqr):
                    tmp.append(iobs)
            if len(tmp) > 0:
                station['observations'] = tmp
                data_to_save2['value'].append(station)

                count_stations_w_obs += 1
                count_obs += len(tmp)
                nfilter_vals[11] += len(tmp)

                count_filter_type += np.array([ [ ii['ResultSampleFraction'].lower() for ii in tmp ].count(ResultSampleFraction_types[jj]) for jj in range(len(ResultSampleFraction_types)) ])
                

        print("   Working on station {:5d} of {:5d} ...  stations w/ obs = {:5d}   nobs = {}     type = {}".format(iistation+1,nstations,count_stations_w_obs,nfilter_vals,count_filter_type))  # count_obs
        print("Number of stations with actual data:      {}".format(count_stations_w_obs))
        print("Number of observations in total:          {}".format(count_obs))
        print("Number of observations with filter types: {}".format(count_filter_type))
        print("Before filtering for ResultDetectionCondition (filter 2) types are:")
        for iii,ii in enumerate(ResultDetectionCondition_types):
            if ResultDetectionCondition_types[iii] is None:
                print("   {:50s}: {:8d}".format('None',count_detection_cond_type[iii]))
            elif ResultDetectionCondition_types[iii] == '':
                print("   {:50s}: {:8d}".format('[blank]',count_detection_cond_type[iii]))
            else:
                print("   {:50s}: {:8d}".format(ResultDetectionCondition_types[iii],count_detection_cond_type[iii]))
        print("   {:50s}: {:8d}".format("TOTAL",np.sum(count_detection_cond_type)))
        if np.sum(count_detection_cond_type) != nfilter_vals[1]:
            raise ValueError('Missing some ResultDetectionCondition')

        with open(filename, 'w', encoding='utf-8') as ff:
            json.dump(data_to_save2, ff, ensure_ascii=False, indent=4)
        print("Wrote data to: {}".format(filename))

        



    # # get DOIs
    # filename = os.path.join('..','data','step_2_filtered_data',subfoldername,variable.replace(',','').replace(' ','_')+"_obs.json"
    # if os.path.exists(filename):

    #     print("Read data from: {}".format(filename))
    #     with open(filename, 'r', encoding='utf-8') as ff:
    #         data_obs = json.load(ff)

    #     iDOI = np.unique([ ii['DOI'] for ii in data_obs['value'] ])
    #     DOI = list( np.unique( DOI + list(iDOI) ) )

    #     print("Number of DOIs collected: {}".format(len(DOI)))


        

# # request informtion for these DOIs from DataStream
# tmp = []
# for iDOI in DOI:
    
#     variable_encode = variable.replace(',','%2C').replace(' ','%20')
#     api_str = "https://api.datastream.org/v1/odata/v4/Metadata?$top=5000&$filter=DOI%20eq%20%27"+iDOI+"%27&$select=DOI%2CDatasetName%2CDataUploadOrganization%2CDataCollectionOrganization"

#     headers = {'x-api-key': '{0}'.format(DATASTREAM_API_KEY)}
#     response = requests.get(api_str, headers=headers)

#     if check_status_datastream(response.status_code):
#         # load data
#         data_doi_new = json.loads(response.content.decode('utf-8'))
#         keys = data_doi_new.keys()
#         if len(data_doi_new['value']) > 1:
#             raise ValueError("DOI {} found multiple times. This can't happen...")
#         else:
#             tmp.append( data_doi_new['value'][0] )
#     else:
#         tmp.append( {} )

# data_doi = { 'value': tmp}

# filename = os.path.join('..','data','step_2_filtered_data',subfoldername,'doi.json')
# with open(filename, 'w', encoding='utf-8') as ff:
#     json.dump(data_doi, ff, ensure_ascii=False, indent=4)
# print("Wrote data to: {}".format(filename))

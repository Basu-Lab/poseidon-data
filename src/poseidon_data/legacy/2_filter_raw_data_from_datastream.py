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
#version_offline = '20240117'  #'20240117' # when were data downloaded? name of folder in "offline_data";
versions_offline = ['20240117','20250808']

# filter 11 is removing outliers
# --> 'station-wise'   :: mean/std-dev and median/IQR are derived per stations 
# --> 'variable-wise'  :: mean/std-dev and median/IQR are derived across all stations
# --> 'after-merge'    :: filtering will be applied after merging; not in this script 
filter_11_method = 'after-merge'   


# name of subfolder for filtered data
subfoldername = '{:04d}{:02d}{:02d}'.format(datetime.datetime.today().year,datetime.datetime.today().month,datetime.datetime.today().day)
subfolderpath = os.path.join('..','data','step_2_filtered_data',subfoldername)

if not(os.path.exists(subfolderpath)):
    os.mkdir(subfolderpath)
if not(os.path.exists(os.path.join(subfolderpath,'figures'))):
    os.mkdir(os.path.join(subfolderpath,'figures'))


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
import re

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

def get_only_data_with_obs(variable, subfoldername, versions_offline):

    filename = os.path.join('..','data','step_2_filtered_data',subfoldername,variable.replace(',','').replace(' ','_')+"_tmp.json")
    if not(os.path.exists(filename)): #True: #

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

    return only_data_with_obs

    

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
              #"Inorganic nitrogen (ammonia, nitrate and nitrite)",  # as N    ------> Nandita/Kim "dont do this one anymore" (Aug 25, 2025)
              "Organic Nitrogen",                                    # as N
              "Total Nitrogen, mixed forms",                         # as N
              "Inorganic nitrogen (nitrate and nitrite)",            # as N
              "Nitrate",                                             # as N or NO3 * 0.225 = as N
              "Nitrite",                                             # as N or NO2 * 0.304 = as N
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
                                  '(Recovered)',                                                      # we are setting this --> value was zero and detection limit given --> set to detection limit value
                                  'Above Detection/Quantification Limit',
                                  'Below Detection/Quantification Limit',
                                  'Below Detection/Quantification Limit (Recovered)',                 # we are setting this --> value was empty but detection limit given --> set to detection limit value
                                  'Zero value set to median detection limit this method (Recovered)', # we are setting this --> value was zero and no detection limit given --> median of detection limits of this methods was used
                                  'Zero value set to median detection limit all methods (Recovered)', # we are setting this --> value was zero and no det. limit and det. method was given --> median of det. limits of all methods for this variable was used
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

# -----------------------------------------
# start with filtering here
# -----------------------------------------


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
    print("MonitoringLocationType_count (stations):")
    for ii in range(len(MonitoringLocationType_count)):
        if (MonitoringLocationType_count[ii] > 0):
            print("   {:20s}: {:6d} ({:3.1f}%)".format(MonitoringLocationType_types_all[ii],MonitoringLocationType_count[ii],MonitoringLocationType_count[ii]/np.sum(MonitoringLocationType_count)*100.))

    # -------------------------------
    # get observations
    # -------------------------------
    only_data_with_obs = get_only_data_with_obs(variable, subfoldername, versions_offline)

    # -------------------------------
    # get org types of stations --> to count how many datapoints of each type we have after each filter
    # -------------------------------

    # read CSV lookup manually created containing data data provider org types
    csvfile = os.path.join('..','data','step_1_offline_data','doi_raw_stations_orgtype.csv')
    if not( os.path.exists(csvfile) ):
        raise ValueError('File {} does not exist. Please create csv file with header: "DOI,Dataset Name,Data Collection Organization,Org Type". First columns can be filled with "python datastream/src/post-processing/get_station_DOIs_raw_data.py". Last column needs to be filled manally deciding which data provider type this is.'.format(csvfile))
    else:
        doi_lookup = pd.read_csv(csvfile)

    # create empty dictionary with current data providers
    lookup_org_type_by_DOI = { ii['DOI']: '' for ii in only_data_with_obs }

    # go through all and see if we have info in CSV lookup manually created
    for iDOI in lookup_org_type_by_DOI.keys():

        iorgtype = list(doi_lookup[doi_lookup['DOI']==iDOI]['Org Type'])
        if len(iorgtype) == 1:
            lookup_org_type_by_DOI[iDOI] = iorgtype[0].strip().lower()
        else:
            raise ValueError('DOI {} was found {} times in lookup file {}. Expected to find it exactly ones.'.format(iDOI,len(iorgtype),csvfile))

    org_types = np.unique(list(lookup_org_type_by_DOI.values()))
    

    # -------------------------------
    # get detection limits for this variable
    # -------------------------------
    csvfile = os.path.join('..','data','step_2_filtered_data',subfoldername,'figures','detection_limit_info_{}.csv'.format(variable.replace(',','').replace(' ','_')))

    if True: #not( os.path.exists(csvfile) ):

        df = pd.DataFrame([ [ii['ResultAnalyticalMethodName'].strip(),ii['ResultDetectionQuantitationLimitMeasure'],ii['ResultDetectionQuantitationLimitUnit'],ii['MethodSpeciation']]
                                for ii in only_data_with_obs if not( #ii['ResultDetectionQuantitationLimitUnit']=='' and
                                                                     ii['ResultDetectionQuantitationLimitMeasure']=='') ],
                              columns=['ResultAnalyticalMethodName','ResultDetectionQuantitationLimitMeasure','ResultDetectionQuantitationLimitUnit','MethodSpeciation']
                              ).sort_values(by='ResultAnalyticalMethodName').reset_index(drop=True)

        # add variable name
        df.insert(0, "variable", variable)

        # standardize such that unit conversion and speciation conversion can happen
        df_select = df.rename(columns = {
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

        # convert to dataframe
        df_select = pd.DataFrame(df_select)
    
        # save to CSV
        df_select.to_csv(csvfile, index=False)  # index=False avoids writing the row numbers
        print("Wrote: {}".format(filename))

    lookup_detection_limit_variable_all_obs = pd.read_csv(csvfile)

    # get all methods
    methods = lookup_detection_limit_variable_all_obs["ResultAnalyticalMethodName"].unique().tolist()   # dropna().

    # get all speciations
    speciations = lookup_detection_limit_variable_all_obs["MethodSpeciation"].unique().tolist()  # .dropna()

    # group by both variable, method, speciation
    #        -------------------------------------------------------------------------------------------------------------------------
    #                                    variable                         ResultAnalyticalMethodName MethodSpeciation   median  count
    #        0  Soluble Reactive Phosphorus (SRP)                                          Anions IC             as P  0.01000    141
    #        1  Soluble Reactive Phosphorus (SRP)  Environment Canada Protocol (1979) Analytical ...   as Unspecified  0.00020      3
    #        2  Soluble Reactive Phosphorus (SRP)  Historical method not provided, but based on l...             as P  0.00567    390
    #        3  Soluble Reactive Phosphorus (SRP)                                             NUTR_L             as P  0.00400   8773
    #        4  Soluble Reactive Phosphorus (SRP)               Persulfate digestion and colorimetry             as P  0.00100     75
    #        5  Soluble Reactive Phosphorus (SRP)                Phosphorus, Total Reactive in Water             as P  0.00100     88
    #        6  Soluble Reactive Phosphorus (SRP)  The soluble reactive phosphorous concentration...             as P  0.00020     42
    #        -------------------------------------------------------------------------------------------------------------------------
    lookup_detection_limit_variable_median_per_method_and_speciation = (
        lookup_detection_limit_variable_all_obs.groupby(["variable", "ResultAnalyticalMethodName", "MethodSpeciation"])["ResultValue"]
          .agg(median="median", count="count")  # calculate median and number of values
          .reset_index()  # turn index into columns
    )
    # sort by method and then speciation 
    lookup_detection_limit_variable_median_per_method_and_speciation = lookup_detection_limit_variable_median_per_method_and_speciation.sort_values(
        by=["variable", "ResultAnalyticalMethodName", "MethodSpeciation"]
    ).reset_index(drop=True)

    # group by both variable, speciation
    #        --------------------------------------------------------------------
    #                                    variable MethodSpeciation  median  count
    #        0  Soluble Reactive Phosphorus (SRP)             as P  0.0020  11059
    #        1  Soluble Reactive Phosphorus (SRP)   as Unspecified  0.0002      3
    #        --------------------------------------------------------------------
    #
    # --> sum of counts differ compared to above due to group-by does ignore NaNs
    # 
    lookup_detection_limit_variable_median_per_speciation = (
        lookup_detection_limit_variable_all_obs.groupby(["variable", "MethodSpeciation"])["ResultValue"]
          .agg(median="median", count="count")  # calculate median and number of values
          .reset_index()  # turn index into columns
    )
    # sort by method and then speciation 
    lookup_detection_limit_variable_median_per_speciation = lookup_detection_limit_variable_median_per_speciation.sort_values(
        by=["variable", "MethodSpeciation"]
    ).reset_index(drop=True)
    

    # # ------------------
    # # How do we handle cases where no detection limit is specified [from context: cases where value is 0.0 but no detection limit specified]?
    # # (A) Do these stations with no detection limit value have a tag for what method was used?
    # # (B) Also if the particular data doesnt have that [method] tag, is it possible that other datapoints for that station have that [method] tag?
    # # ------------------

    # print('')
    # print('Datastream variable: {}'.format(variable))
    # print('')

    # # all datapoints where ResultValue == 0.0
    # df = pd.DataFrame([ [ii['LocationId'],ii['ResultAnalyticalMethodName'],ii['ResultDetectionQuantitationLimitMeasure'],ii['ResultDetectionQuantitationLimitUnit'],ii['MethodSpeciation']]
    #                         #for ii in only_data_with_obs if (not(ii['ResultValue'] == '') and (float(ii['ResultValue'])==0.0)) ],
    #                         for ii in only_data_with_obs if (not(ii['ResultValue'] == '') and (float(ii['ResultValue'])<=0.0)) ],
    #                       columns=['LocationId','ResultAnalyticalMethodName','ResultDetectionQuantitationLimitMeasure','ResultDetectionQuantitationLimitUnit','MethodSpeciation']
    #                       ).sort_values(by='ResultAnalyticalMethodName').reset_index(drop=True)
    # print('Number of observations with ResultValue <= 0.0:                          {} (of {} observations)'.format(len(df),len(only_data_with_obs)))

    # # filter ones with no 'ResultDetectionQuantitationLimitMeasure' --> answer (A)
    # df2 = df[ df['ResultDetectionQuantitationLimitMeasure'] == '' ]
    # print('Number of observations with ResultValue <= 0.0 and DetectionLimit == "": {} (of {} observations)'.format(len(df2),len(only_data_with_obs)))
    # print('')
    # print('---------------------------------------------------------------------------------------------------')
    # print('Answer A: Do these stations with no detection limit value have a tag for what method was used?')
    # print('---------------------------------------------------------------------------------------------------')
    # print('They have these "ResultAnalyticalMethodName":\n{}'.format(df2["ResultAnalyticalMethodName"].value_counts().reset_index(name="count")))

    # # see for how many datapoints there are methods specified at same location --> answer (B)
    # # condition: both columns empty ("")
    # mask = (
    #     (df2["ResultDetectionQuantitationLimitMeasure"] == "") &
    #     (df2["ResultAnalyticalMethodName"] == "")
    # )

    # # get all location IDs in df2 that match the condition
    # locs_with_empty = df2.loc[mask, "LocationId"].unique()

    # # now check in full df where method name is specified (not empty)
    # locs_with_specified = df.loc[df["ResultAnalyticalMethodName"] != "", "LocationId"].unique()

    # # intersection → locations that have empty entries in df2 but also specified entries in df
    # result_locs = set(locs_with_empty).intersection(locs_with_specified)

    # # if you want the df2 subset for those locations:
    # df3 = df2[df2["LocationId"].isin(result_locs) & mask]

    # print('')
    # print('---------------------------------------------------------------------------------------------------')
    # print('Answer B: If the particular data doesnt have that [method] tag, is it possible that other datapoints for that station have that [method] tag?')
    # print('---------------------------------------------------------------------------------------------------')
    # print('Number of stations where some datapoints have no method but others do:    {}'.format(len(result_locs)))
    # print('Number of datapoints where we could potentially borrow from other method: {}'.format(len(df3)))

    # #
    # print('')
    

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

        MonitoringLocationType_count = [ 0 for ii in range(len(MonitoringLocationType_types_all)) ]

        iiqrs = [1,2,3,4,5,6,7,8,9,10,20,30,50]
        iqr_to_apply = 6
        if filter_11_method == 'station-wise':
            count_ndata_iiqr = {iiqr : 0 for iiqr in iiqrs}

        # data saved in the end
        data_to_save = {'value': []}
        # number of filters
        nfilters = 12
        # count overall datapoints after each filter
        nfilter_vals = [ 0  for ii in range(nfilters) ]
        # count overall datapoints after each filter per org_type
        nfilter_vals_org_types = { org_type : [ 0  for ii in range(nfilters) ] for org_type in org_types }
        for iistation,istation in enumerate(data_loc['value']):

            if (iistation % 100 == 0):
                print("    Working on station {:5d} of {:5d} ...  stations w/ obs = {:5d}   nobs = {}     type = {}".format(
                    iistation,nstations,count_stations_w_obs,nfilter_vals,count_filter_type))  # count_obs

            if not(silent):
                print('-------------------')
                print(istation)
                print('-------------------')

            station_id = istation['Id']
            station_doi = istation['DOI']
            station_orgtype = lookup_org_type_by_DOI[istation['DOI']]

            # filter 0: data of this station
            only_data_with_obs_istation0 = [ ii for ii in only_data_with_obs if ( (ii['LocationId'] == station_id) ) ]
            ifilter = 0
            nfilter_vals[ifilter] += len(only_data_with_obs_istation0)
            nfilter_vals_org_types[station_orgtype][ifilter] += len(only_data_with_obs_istation0)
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
            nfilter_vals_org_types[station_orgtype][ifilter] += len(only_data_with_obs_istation1)
            #print('filter {}: n={}'.format(ifilter,nfilter_vals[ifilter]))

            # filter 2: make sure ResultDetectionCondition is set to None or if set to BelowDetectionLimit use DetectionLimit to set Value and set ResultValues that are 0.0 to DetectionLimit
            for ii in only_data_with_obs_istation1:
                
                if ii['ResultDetectionCondition'] == 'Below Detection/Quantification Limit':

                    # detection limit and unit are given --> set value to that value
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

                    # detection limit and/or unit is not given --> use median of detection limits of this method "ResultAnalyticalMethodName"
                    else:

                        print('>>> problem 1: cant deal with Id {}'.format(ii['Id']))
                        print('>>> {}'.format(ii))
                        print('')

                        stop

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

                        # detection limit and/or unit is not given --> use median of detection limits of this method "ResultAnalyticalMethodName"
                        else:

                            ilookup = lookup_detection_limit_variable_median_per_method_and_speciation[
                                # this variable
                                (lookup_detection_limit_variable_median_per_method_and_speciation['variable']==variable) &
                                # method name may contain special characters (like parenthesis) --> need to escape them
                                (lookup_detection_limit_variable_median_per_method_and_speciation['ResultAnalyticalMethodName'].str.contains(re.escape(ii['ResultAnalyticalMethodName']), case=False, na=False, regex=True)) &
                                # speciation may be PO4 but lookup table was already standardized to "as P" and "as N" --> take only first 4 characters and make sure to replace speciation when value gets replaced (its zero values speciation does not matter)
                                (lookup_detection_limit_variable_median_per_method_and_speciation['MethodSpeciation']==ii['MethodSpeciation'][0:4])
                                ]

                            # if ii['Id'] == '162209056':
                            #     stop
                                
                            if ( len(ilookup) == 1 ):

                                # # method found --> use median detection limit of this method --> make sure to set speciation to what lookup had
                                # # 'ResultDetectionCondition' = 'Zero value set to median detection limit this method (Recovered)'
                                # print('    >>> Replace #1: {:.1f} {:6s} measured w/ {:20s} with median={:.3f} {:6s} measured w/ {:20s} (based on {} values)'.format(
                                #     float(ii['ResultValue']),
                                #     ii['MethodSpeciation'],
                                #     ii['ResultAnalyticalMethodName'],
                                #     #
                                #     ilookup['median'].values[0],
                                #     ilookup['MethodSpeciation'].values[0],
                                #     ilookup['ResultAnalyticalMethodName'].values[0],
                                #     ilookup['count'].values[0]))

                                ii['ResultValue'] = ilookup['median'].values[0]
                                ii['MethodSpeciation'] = ilookup['MethodSpeciation'].values[0]
                                ii['ResultAnalyticalMethodName'] =  ilookup['ResultAnalyticalMethodName'].values[0]
                                ii['ResultUnit'] = 'mg/L'
                                ii['ResultDetectionQuantitationLimitUnit'] = 'mg/L'
                                ii['ResultDetectionQuantitationLimitMeasure'] = ilookup['median'].values[0]
                                ii['ResultDetectionCondition'] = 'Zero value set to median detection limit this method (Recovered)'
                                    
                            else:

                                # maybe method speciation isnt given (lead to "problem 2" for small number of datapoints) --> use a default
                                if ii['MethodSpeciation'] == '' or ii['MethodSpeciation'] == 'as Unspecified' or  ii['MethodSpeciation'] == 'of Organic N':
                                    if variable in [
                                            "Soluble Reactive Phosphorus (SRP)",
                                            "Orthophosphate",
                                            "Total Phosphorus, mixed forms"
                                            ]:
                                        ii['MethodSpeciation'] = 'as P'
                                    elif variable in [
                                            "Organic Nitrogen",                                    # as N
                                            "Total Nitrogen, mixed forms",                         # as N
                                            "Nitrite",                                             # as N or NO2 * 0.304 = as N
                                            "Inorganic nitrogen (nitrate and nitrite)",            # as N   
                                            "Nitrate"
                                            ]:
                                        ii['MethodSpeciation'] = 'as N'
                                    
                                # no method found --> use median detection limit value for this variable (across all methods)
                                # 'ResultDetectionCondition' = 'Zero value set to median detection limit all methods (Recovered)'
                                ilookup = lookup_detection_limit_variable_median_per_speciation[
                                    # this variable
                                    (lookup_detection_limit_variable_median_per_speciation['variable']==variable) &
                                    # speciation may be PO4 but lookup table was already standardized to "as P" and "as N" --> take only first 4 characters and make sure to replace speciation when value gets replaced  (its zero values speciation does not matter)
                                    (lookup_detection_limit_variable_median_per_speciation['MethodSpeciation']==ii['MethodSpeciation'][0:4])
                                    ]

                                if ( len(ilookup) == 1 ):

                                    # # median for this variable and speciation found -->
                                    # print('    >>> Replace #2: {:.1f} {:6s} measured w/ {:20s} with median={:.3f} {:6s} measured w/ {:20s} (based on {} values)'.format(
                                    #     float(ii['ResultValue']),
                                    #     ii['MethodSpeciation'],
                                    #     ii['ResultAnalyticalMethodName'],
                                    #     #
                                    #     ilookup['median'].values[0],
                                    #     ilookup['MethodSpeciation'].values[0],
                                    #     'any method',
                                    #     ilookup['count'].values[0]))

                                    ii['ResultValue'] = ilookup['median'].values[0]
                                    ii['MethodSpeciation'] = ilookup['MethodSpeciation'].values[0]
                                    ii['ResultAnalyticalMethodName'] =  'any method (Recovered)'
                                    ii['ResultUnit'] = 'mg/L'
                                    ii['ResultDetectionQuantitationLimitUnit'] = 'mg/L'
                                    ii['ResultDetectionQuantitationLimitMeasure'] = ilookup['median'].values[0]
                                    ii['ResultDetectionCondition'] = 'Zero value set to median detection limit all methods (Recovered)'

                                else:
                                    
                                    print('>>> problem 2: cant deal with Id {} -->'.format(ii['Id']))
                                    print('>>> {}'.format(ii))
                                    print('')

                                    stop

                count_detection_cond_type[ResultDetectionCondition_types.index(ii['ResultDetectionCondition'])] += 1
            
            if source == 'offline':
                only_data_with_obs_istation2 = [ ii for ii in only_data_with_obs_istation1 if ( (ii['ResultDetectionCondition']  is None) or
                                                                                                (ii['ResultDetectionCondition'] == '(Recovered)') or
                                                                                                (ii['ResultDetectionCondition'] == 'Below Detection/Quantification Limit (Recovered)') or
                                                                                                (ii['ResultDetectionCondition'] == 'Zero value set to median detection limit this method (Recovered)') or
                                                                                                (ii['ResultDetectionCondition'] == 'Zero value set to median detection limit all methods (Recovered)') or
                                                                                                (ii['ResultDetectionCondition']  == '') ) ]
                #
                # make sure that these conditions are all listed in "3_merge_filtered_data" when remark code is set (e.g., for WRTDS to know that this is an adjusted value)
                #
            else:
                only_data_with_obs_istation2 = [ ii for ii in only_data_with_obs_istation1 if ( (ii['ResultDetectionCondition']  is None) or
                                                                                                (ii['ResultDetectionCondition'] == '(Recovered)') or
                                                                                                (ii['ResultDetectionCondition'] == 'Below Detection/Quantification Limit (Recovered)') or
                                                                                                (ii['ResultDetectionCondition'] == 'Zero value set to median detection limit this method (Recovered)') or
                                                                                                (ii['ResultDetectionCondition'] == 'Zero value set to median detection limit all methods (Recovered)') ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation2)
            nfilter_vals_org_types[station_orgtype][ifilter] += len(only_data_with_obs_istation2)
            #print('filter {}: n={}'.format(ifilter,nfilter_vals[ifilter]))

            # filter 3: make sure ResultStatusID is set to be Accepted, Final, Validated, or None
            only_data_with_obs_istation3 = [ ii for ii in only_data_with_obs_istation2 if ( not(ii['ResultStatusID'] in ResultStatusID_notypes) ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation3)
            nfilter_vals_org_types[station_orgtype][ifilter] += len(only_data_with_obs_istation3)
            #print('filter {}: n={}'.format(ifilter,nfilter_vals[ifilter]))

            # filter 4: make sure units will be convertible
            only_data_with_obs_istation4 = [ ii for ii in only_data_with_obs_istation3 if ( (ii['ResultUnit'] in ResultUnit_types) ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation4)
            nfilter_vals_org_types[station_orgtype][ifilter] += len(only_data_with_obs_istation4)

            only_data_with_obs_istation4_tmp = data_unit_conversion(only_data_with_obs_istation4)
            only_data_with_obs_istation4 = only_data_with_obs_istation4_tmp

            # filter 5: make sure ResultSampleFraction is one of the specified ones (e.g., 'filtered', 'unfiltered')
            only_data_with_obs_istation5 = [ ii for ii in only_data_with_obs_istation4 if (  (ii['ResultSampleFraction'].lower() in ResultSampleFraction_types) ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation5)
            nfilter_vals_org_types[station_orgtype][ifilter] += len(only_data_with_obs_istation5)

            # filter 6: make sure ResultValueType is one of the specified ones (i.e., 'actual')
            only_data_with_obs_istation6 = [ ii for ii in only_data_with_obs_istation5 if ( (ii['ResultValueType'].lower() in ResultValueType_types) ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation6)
            nfilter_vals_org_types[station_orgtype][ifilter] += len(only_data_with_obs_istation6)

            # filter 7: make sure MethodSpeciation is one of the specified ones (i.e., 'as N', 'as P', 'as NO2')
            only_data_with_obs_istation7 = [ ii for ii in only_data_with_obs_istation6 if ( (ii['MethodSpeciation'] in MethodSpeciation_types) ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation7)
            nfilter_vals_org_types[station_orgtype][ifilter] += len(only_data_with_obs_istation7)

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
            nfilter_vals_org_types[station_orgtype][ifilter] += len(only_data_with_obs_istation8)

            # if len(only_data_with_obs_istation8) > 1:
            #     stop

            # filter 9: make sure MonitoringLocationType is one of the specified ones (i.e., 'River/Stream')
            station_info = [ [ ii for ii in data_loc['value'] if ii['Id'] == jj['LocationId'] ] for jj in only_data_with_obs_istation8 ]

            # count number of datapoints in various location groups (before filtering)
            idx = [ MonitoringLocationType_types_all.index(ss[0]['MonitoringLocationType']) for ss in station_info ]
            for iidx in idx:
                MonitoringLocationType_count[iidx] += 1
            # print('MonitoringLocationType_count: {}'.format(MonitoringLocationType_count))
            
            idx = [ ss[0]['MonitoringLocationType'] in MonitoringLocationType_types for ss in station_info ]
            only_data_with_obs_istation9 = list(np.array(only_data_with_obs_istation8)[idx])
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation9)
            nfilter_vals_org_types[station_orgtype][ifilter] += len(only_data_with_obs_istation9)

            # filter 10: make sure data points are all in date-range; if none, remove station
            only_data_with_obs_istation10 = [ ii for ii in only_data_with_obs_istation9
                                              if ( (ii['ActivityStartDate'] >= daterange_start) and (ii['ActivityStartDate'] <= daterange_end) ) ]
            ifilter += 1
            nfilter_vals[ifilter] += len(only_data_with_obs_istation10)
            nfilter_vals_org_types[station_orgtype][ifilter] += len(only_data_with_obs_istation10)

            # -----------------------------------
            # filter 11 now applied after merging
            # -----------------------------------
            # filter 11: make sure ResultValue is < mean + 6*std-dev (mean, std-dev derived for all datapoints)
            if filter_11_method == 'station-wise':

                # if filter_11_method == 'station-wise'  --> applied here because mean/stddev or median/IQR calculation needs only this station's data
                if len(only_data_with_obs_istation10) > 0:

                    data_tmp = [ ii['ResultValue'] for ii in only_data_with_obs_istation10 ]

                    med = np.median(data_tmp)
                    iqr = np.percentile(data_tmp,75)-np.percentile(data_tmp,25)

                    if iqr == 0.0:
                        nkeep = len([ ii['ResultValue'] for ii in only_data_with_obs_istation10 if (ii['ResultValue'] < med + iqr*iqr_to_apply) ])
                        print('station {:8s}: med={:6.4f} iqr={:6.4f} based on {:4d} observations --> keeping {}'.format(
                            only_data_with_obs_istation10[0]['LocationId'],med,iqr,len(data_tmp),nkeep))

                        stop

                    # some stats for the end: keep values < median + 6 * IQR
                    # - "<" is important such that stations where all values are set to detection limit will have IQR=0.0 and we want to get rid of those stations
                    # - "<=" would keep all of them
                    for iiqr in iiqrs:
                        # count number of observations that will be discarded
                        count_ndata_iiqr[iiqr] += np.sum(data_tmp >= (med + iiqr*iqr))

                    only_data_with_obs_istation11 = [ ii for ii in only_data_with_obs_istation10 if (ii['ResultValue'] < med + iqr*iqr_to_apply) ]
            
                else:
                    only_data_with_obs_istation11 = only_data_with_obs_istation10

                ifilter += 1
                nfilter_vals[ifilter] += len(only_data_with_obs_istation11)
                nfilter_vals_org_types[station_orgtype][ifilter] += len(only_data_with_obs_istation11)

            elif filter_11_method == 'variable-wise':
                
                # if filter_11_method == 'variable-wise' --> applied only at the end because mean/stddev or median/IQR calculation needs all data 
                only_data_with_obs_istation11 = only_data_with_obs_istation10

                #ifilter += 1
                #nfilter_vals[ifilter] += len(only_data_with_obs_istation11)
                #nfilter_vals_org_types[station_orgtype][ifilter] += len(only_data_with_obs_istation11)

            elif filter_11_method == 'after-merge':

                only_data_with_obs_istation11 = only_data_with_obs_istation10

            else:
                raise ValueError('Filter method "{}" for fileter 11 not implemented.'.format(filter_11_method))

            only_data_with_obs_istation = only_data_with_obs_istation11


            only_data_with_obs_istation = only_data_with_obs_istation10

            if len(only_data_with_obs_istation) != 0:

                if not(silent):
                    print("only_data_with_obs_istation = ",only_data_with_obs_istation)

                count_obs += len(only_data_with_obs_istation)
                count_stations_w_obs += 1

                if (count_obs != nfilter_vals[ifilter]):
                    raise ValueError('Not matching station counts. Should not happen.')

                if (count_obs != np.sum([ nfilter_vals_org_types[org_type][ifilter] for org_type in org_types])):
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
        if filter_11_method == 'variable-wise':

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

            med = np.median(data_tmp)
            iqr = np.percentile(data_tmp,75)-np.percentile(data_tmp,25)

            if count_stations_w_obs > 0:
                print("All observations:")
                print("   Mean:   {:.4f}".format(np.mean(data_tmp)))
                print("   Stddev: {:.4f}".format(np.std(data_tmp)))
                print("   Max:    {:.4f}".format(np.max(data_tmp)))
                for istddev in iiqrs:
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
                for iiqr in iiqrs:
                    ndata = np.sum(data_tmp>(med+iiqr*iqr))
                    if (iiqr == iqr_to_apply):
                        extra_str = ' <<< this one is used/applied'
                    else:
                        extra_str = ''
                    print("   number of datapoints larger than median + {:2d}*IQR:    {:5d}  ({:6.4f}% of datapoints)  {}".format(iiqr,ndata,ndata/len(data_tmp)*100.,extra_str))
                print('   Note: (datapoints that are larger than max_threshold need to be added to these numbers)')

        elif filter_11_method == 'station-wise':
            
            # just print the stats
            print("All observations:")
            print("   Median:   (varies; derived per station)")
            print("   IQR:      (varies; derived per station)")
            print("   Max:      (varies; derived per station)")
            ndata_filter10 = nfilter_vals[10]
            for iiqr in iiqrs:
                ndata = count_ndata_iiqr[iiqr]
                if (iiqr == iqr_to_apply):
                    extra_str = ' <<< this one is used/applied'
                else:
                    extra_str = ''
                print("   number of datapoints larger than median + {:2d}*IQR:    {:5d}  ({:6.4f}% of datapoints)  {}".format(iiqr,ndata,ndata/ndata_filter10*100.,extra_str))

        elif filter_11_method == 'after-merge':
            print('filter 11 will be applied after merging')

        else:
            raise ValueError('Filter method "{}" for filter 11 not implemented.'.format(filter_11_method))
        # done with filter 11: outlier detection

        count_stations_w_obs = 0
        count_filter_type = np.array([ 0 for jj in range(len(ResultSampleFraction_types)) ])
        nfilter_vals[11] = 0
        count_obs = 0
        nstations = len(data_to_save['value'])
        for station in data_to_save['value']:

            tmp = []
            for iobs in station['observations']:

                if filter_11_method == 'variable-wise':
                    # here is where variable-wise filtering actually happens
                    if (float(iobs['ResultValue']) < med+iqr_to_apply*iqr):  #if (float(iobs['ResultValue']) < mu+sig_to_apply*sig):
                        tmp.append(iobs)
                elif filter_11_method == 'station-wise':
                    # we do not do anything here since filtering already happened
                    tmp.append(iobs)
                elif filter_11_method == 'after-merge':
                    # we do not do anything here since filtering will be done after merge
                    tmp.append(iobs)
                else:
                    raise ValueError('Filter method "{}" for filter 11 not implemented.'.format(filter_11_method))
                
            if len(tmp) > 0:
                station['observations'] = tmp
                data_to_save2['value'].append(station)

                count_stations_w_obs += 1
                count_obs += len(tmp)
                nfilter_vals[11] += len(tmp)
                nfilter_vals_org_types[lookup_org_type_by_DOI[station['DOI']]][11] += len(tmp)

                count_filter_type += np.array([ [ ii['ResultSampleFraction'].lower() for ii in tmp ].count(ResultSampleFraction_types[jj]) for jj in range(len(ResultSampleFraction_types)) ])
                

        print("   Working on station {:5d} of {:5d} ...  stations w/ obs = {:5d}   nobs = {}     type = {}".format(iistation+1,nstations,count_stations_w_obs,nfilter_vals,count_filter_type))  # count_obs

        print('')
        print("Number of stations with actual data:      {}".format(count_stations_w_obs))
        print("Number of observations in total:          {}".format(count_obs))
        print("Number of observations with filter types: {}".format(count_filter_type))

        print('')
        print("Before filtering for ResultDetectionCondition but after adjusting zero values etc (filter 2) types are:")
        for iii,ii in enumerate(ResultDetectionCondition_types):
            if ResultDetectionCondition_types[iii] is None:
                print("   {:65s}: {:8d}".format('None',count_detection_cond_type[iii]))
            elif ResultDetectionCondition_types[iii] == '':
                print("   {:65s}: {:8d}".format('[blank]',count_detection_cond_type[iii]))
            else:
                print("   {:65s}: {:8d}".format(ResultDetectionCondition_types[iii],count_detection_cond_type[iii]))
        print("   {:65s}: {:8d}".format("TOTAL",np.sum(count_detection_cond_type)))
        if np.sum(count_detection_cond_type) != nfilter_vals[1]:
            raise ValueError('Missing some ResultDetectionCondition')

        print("MonitoringLocationType_count (observations) before filtering for only river/stream (filter 9):")
        for ii in range(len(MonitoringLocationType_count)):
            if (MonitoringLocationType_count[ii] > 0):
                print("   {:20s}: {:6d} ({:3.1f}%)".format(MonitoringLocationType_types_all[ii],MonitoringLocationType_count[ii],MonitoringLocationType_count[ii]/np.sum(MonitoringLocationType_count)*100.))

        # print distribution of datapoints across org types and filters
        print('')
        print('Number of datapoints after each filter per org-type:')
        for org_type in org_types:
            print('  {}: {}'.format(org_type,nfilter_vals_org_types[org_type]))
        print('  {}: {}'.format('TOTAL',nfilter_vals))
        filename_stats = os.path.join('..','data','step_2_filtered_data',subfoldername,variable.replace(',','').replace(' ','_')+"_stats.json")
        nfilter_vals_org_types['total'] = nfilter_vals
        with open(filename_stats, 'w', encoding='utf-8') as ff:
            json.dump(nfilter_vals_org_types, ff, ensure_ascii=False, indent=4)
        print("Wrote data to: {}".format(filename_stats))

        with open(filename, 'w', encoding='utf-8') as ff:
            json.dump(data_to_save2, ff, ensure_ascii=False, indent=4)
        print('')
        print("Wrote data to: {}".format(filename))

        #stop
        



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
